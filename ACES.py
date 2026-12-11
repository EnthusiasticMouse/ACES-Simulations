import stim
import numpy as np
import math
import random
import sys

def genCliffordEigenStates(pauli_string,prop_pauli,N_QUBITS):
  prep = ["I"] * N_QUBITS
  measurement = ["I"] * N_QUBITS
  # this looks dreadful but basically provides operators for each clifford to:
  #   prepare each eigenstate
  #   flip between eigenstates
  #   correct for measurement in the computational basis
  prep_map = {
      "I":["I"],
      "X":["H"],
      "Y":["H","S"],
      "Z":["I"]
  }
  m_map= {
      "I":["H"],
      "X":["H"],
      "Y":["S_DAG","H"],
      "Z":["I"]
  }

  for pauli_index in range(len(pauli_string)):
    
    paulis = ["I","X","Y","Z"]
    
    gate = paulis[pauli_string[pauli_index]]
    unitary = prep_map[gate]
    prep[pauli_index] = unitary

    gate = paulis[prop_pauli[pauli_index]]
    unitary = m_map[gate]
    measurement[pauli_index] = unitary
      
  return prep,measurement

def propagate_pauli(circuit, pauli_string):
  c = stim.Tableau.from_circuit(circuit)
  pct = c(pauli_string)
  # print(pct)
  return pct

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


def layer_sampler(circuits,pauli_string,prop_pauli,N_SAMPLES):

  N_QUBITS = circuits[1].num_qubits

  active_qubits = []
  for j in range(N_QUBITS):
    if pauli_string[j] != 0:
      active_qubits.append(j)
  
  circuit_eigenvalue = 0
  
  for i in range( 2 ** N_QUBITS): # for every bit string s

    s = createBitString(i,N_QUBITS)
 
    new_circuits = applyBitString(circuits,prop_pauli,s)
    
    final_circuit = new_circuits[0].copy()
    for j in range(3):
      final_circuit = final_circuit.__iadd__(new_circuits[j+1])
    samples = []
    samples = final_circuit.compile_sampler().sample(N_SAMPLES)

    parity_array = []
    for j in range(len(samples)):
      parity = 1
      for k in range(len(samples[0])):
        if k not in active_qubits: continue
        
        if samples[j][k]: parity = parity * -1
      parity_array.append(parity)

    # if N_QUBITS == 1:
    #   np.set_printoptions(threshold=sys.maxsize)
    #   print(i)
    #   print(samples)
      
    # print(parity_array)
    expectation_value = np.mean(parity_array)
    
    total = 0
    for j in active_qubits:
      
      if s[j]: total += 1

    s_sign = 1

    if (total % 2 == 1): s_sign = -1

    summation_term = (expectation_value * s_sign).round(4)
    # print("Expectation:",expectation_value,"s_sign:", s_sign)
    circuit_eigenvalue += summation_term 
  
  circuit_eigenvalue = circuit_eigenvalue / (2**(N_QUBITS))

  return circuit_eigenvalue

def prepare(clifford_circuit,pauli_string,prop_pauli):
  N_QUBITS = clifford_circuit.num_qubits

  print("Pauli String:", pauli_string)
  print("Propagated Pauli:", prop_pauli)
  
  prep,m_prep = genCliffordEigenStates(pauli_string,prop_pauli,N_QUBITS)

  prep_circuit = stim.Circuit()
  measurement = stim.Circuit()

  # Prepare Pauli Eigenstates
  for i in range(N_QUBITS):

    for gate in prep[i]:
      if gate != "I":
        prep_circuit.append(gate,i)

    for gate in m_prep[i]:
      if gate != "I":
        measurement.append(gate, i)

 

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

  tab = stim.Tableau.from_circuit(clifford_circuit)
  prop_pauli = tab(pauli_string)
  return pauli_string,prop_pauli
  
def p_to_eigenv(p_array,N_QUBITS):
  ev_array = []
  for a in stim.PauliString.iter_all(N_QUBITS):
    j = 0
    total = 0
    for a_prime in stim.PauliString.iter_all(N_QUBITS):
      p = p_array[j]
      
      sign = -1.0
      if a.commutes(a_prime): sign = 1.0
      
      total += p * sign
      j += 1
    ev_array.append(total)

  return ev_array

def get_error_probability(N_QUBITS): # generates random error probability between 0.9 and 1
  p_array = []
  
  for i in range((4**N_QUBITS)-1):
    val = (random.randrange(0,100) / 1000)
    p_array.append(val)
    
  p_array.insert(0,1.0 - sum(p_array))
    
  return p_array