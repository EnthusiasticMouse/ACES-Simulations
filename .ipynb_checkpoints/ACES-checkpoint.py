import stim
import numpy as np
import math

def genCliffordEigenStates(pauli_string,N_QUBITS):
  prep = ["I"] * N_QUBITS
  measurement = ["I"] * N_QUBITS
  # this looks dreadful but basically provides operators for each clifford to:
  #   prepare each eigenstate
  #   flip between eigenstates
  #   correct for measurement in the computational basis
  prep_map = {
      "I":"I",
      "X":"H",
      "Y":"SH",
      "Z":"I"
  }
  m_map= {
      "I":"H",
      "X":"H",
      "Y":"H",
      "Z":"I"
  }

  maps = [prep_map,m_map]
  lists = [prep,measurement]
 
  for pauli_index in range(len(pauli_string)):
    
    paulis = ["I","X","Y","Z"]
    gate = paulis[pauli_string[pauli_index]]
    
    for i in range(len(maps)):
      
      current_map = maps[i]
      current_list = lists[i]
      unitary = current_map[gate]

      current_list[pauli_index] = unitary
      
  return prep,measurement

def getPCAPhase(circuit, pauli_string):
  c = stim.Tableau.from_circuit(circuit)
  pct = c(pauli_string)
  # print(pct)
  return pct.sign

def createBitString(i,N_QUBITS):
  s_bitstring = bin(i)

  # create an s bitstring
  s = []
  for j in range(len(s_bitstring)-1,1,-1):
    s.append(bool(int(s_bitstring[j])))
  for j in range(N_QUBITS - len(s_bitstring)+2):
    s.append(False)
  return s
  
def applyBitString(circuits,pauli_string,s):
  N_QUBITS = circuits[1].num_qubits
  
  switch_operators = ["I"] * N_QUBITS
  switch_map = {
      "I":"X",
      "X":"Z",
      "Y":"Z",
      "Z":"X"
  }
 
  for pauli_index in range(len(pauli_string)):
    
    paulis = ["I","X","Y","Z"]
    
    gate = paulis[pauli_string[pauli_index]]
    
    unitary = switch_map[gate]

    switch_operators[pauli_index] = unitary

  s_circuit = stim.Circuit()
  for i in range(N_QUBITS):
    if s[i]:
      s_circuit.append(switch_operators[i],i)
  
  circuits = [circuits[0],s_circuit,circuits[1],circuits[2]]
  
  return circuits


def fullSampler(circuits,pauli_string,N_SAMPLES):

  N_QUBITS = circuits[1].num_qubits
  
  active_qubits = []
  for j in range(N_QUBITS):
    if pauli_string[j] != 0:
      active_qubits.append(j)
  
  circuit_eigenvalue = 0
  
  for i in range( 2 ** N_QUBITS): # for every bit string s

    s = createBitString(i,N_QUBITS)
    new_circuits = applyBitString(circuits,pauli_string,s)
    
    final_circuit = new_circuits[0]
    for j in range(3):
      final_circuit = final_circuit.__iadd__(new_circuits[j+1])
      
    samples = final_circuit.compile_sampler().sample(N_SAMPLES)

    parity_array = []
    for j in range(len(samples)):
      parity = 1
      for k in range(len(samples[0])):
        if k not in active_qubits: continue
        
        if samples[j][k]: parity = parity * -1
      parity_array.append(parity)


    expectation_value = np.mean(parity_array)
    
    phase = getPCAPhase(new_circuits[2].without_noise(),pauli_string)
    summation_term = (expectation_value * phase).round(4)
    
    # print(expectation_value,summation_term,phase)
    circuit_eigenvalue += summation_term
  
  circuit_eigenvalue = circuit_eigenvalue / (2**(N_QUBITS))

  return circuit_eigenvalue

def prepare(clifford_circuit,pauli_string):
  N_QUBITS = clifford_circuit.num_qubits
  
  prep,m_prep = genCliffordEigenStates(pauli_string,N_QUBITS)

  prep_circuit = stim.Circuit()
  
  # Prepare Pauli Eigenstates
  for i in range(N_QUBITS):
    prep_circuit.append(prep[i],i)


  measurement = stim.Circuit()

  for i in range(N_QUBITS):
    measurement.append(m_prep[i],i)

  measurement.append("M", range(N_QUBITS))

  return [prep_circuit,clifford_circuit,measurement]

def genInitialPaulis(clifford_circuit):
  N_QUBITS = clifford_circuit.num_qubits
  
  pauli_map = {
      "H":"I",
      "S":"Z",
      "I":"I",
      "CX":"ZX"
  }
  
  pauli_string = stim.PauliString(N_QUBITS)

  for gate in clifford_circuit:

    split_gate = str(gate).split(" ")

    modification = pauli_map[split_gate[0]]
    
    if(len(modification) > 1):
      modification_pauli = stim.PauliString({int(split_gate[1]): modification[0],int(split_gate[2]): modification[1]})
      pauli_string = pauli_string * modification_pauli
    else:
      for i in range(len(split_gate)-1):
        modification_pauli = stim.PauliString({int(split_gate[i+1]): modification[0]})
        pauli_string = pauli_string * modification_pauli
  return pauli_string
      