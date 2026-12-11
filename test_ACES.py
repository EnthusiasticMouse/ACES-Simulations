import stim
import ACES

def test_initial_paulis():
    c = stim.Circuit()
    
    pauli_string,prop_pauli = ACES.genInitialPaulis(c)

    assert pauli_string == stim.PauliString(0)

    c.append("CNOT",[0,1])

    pauli_string,prop_pauli = ACES.genInitialPaulis(c)
    assert pauli_string == stim.PauliString("+ZX")

    c.append("H",2)

    pauli_string,prop_pauli = ACES.genInitialPaulis(c)

    assert pauli_string == stim.PauliString("+ZXI")


def test_prepare_function():

    c = stim.Circuit()

    pauli_string = stim.PauliString()

    [prep_circuit,clifford_circuit,measurement] = ACES.prepare(c,pauli_string,pauli_string)

    test_measurement = stim.Circuit()
    test_measurement.append("M",range(0))

    assert prep_circuit == c
    assert clifford_circuit == c
    assert measurement == test_measurement

def test_noise_channel():
    N_Qubits = 4

    p_array = ACES.get_error_probability(N_Qubits)

    assert len(p_array) == 4**N_Qubits

    epsilon = 0.05
    total = sum(p_array)

    assert total < (1+epsilon) and total > (1-epsilon)

def eq_20(c,pauli_string,n_samples):
    tab = stim.Tableau.from_circuit(c)
    prop_pauli = tab(pauli_string)

    circuits = ACES.prepare(c,pauli_string,prop_pauli)
    aces_result = ACES.layer_sampler(circuits,pauli_string,prop_pauli,n_samples)
    
    return aces_result

def noisesless_eq_20():
    c = stim.Circuit("CNOT 0 1")


    pauli_string,prop_pauli = ACES.genInitialPaulis(c.without_noise())

    aces_result = eq_20(c,prop_pauli,2048)

    epsilon = 0.05

    assert aces_result < (1+epsilon) and aces_result > (1-epsilon)

    
def test_negative_clifford_phase():

    c = stim.Circuit("S 0")
    pauli_string = stim.PauliString("X")

    aces_result = eq_20(c,pauli_string,20)

    print(aces_result)

    epsilon = 0.05

    assert aces_result < (1+epsilon) and aces_result > (1-epsilon)


    c = stim.Circuit("S 0")
    pauli_string = stim.PauliString("Y")

    aces_result = eq_20(c,pauli_string,12)

    epsilon = 0.05

    print(aces_result)

    assert aces_result < (-1+epsilon) and aces_result > (-1-epsilon)

def test_eq_14_20():
  p_array = []
  ev_array = []
  while sum(p_array) > 1:
    p_array = ACES.get_error_probability(2)
    
    ev_array = ACES.p_to_eigenv(p_array,2)
  
  input_string = ""
  
  index_arr = [0,4,5,6,1,7,8,9,2,10,11,12,3,13,14,15]
  
  for i in range(len(p_array)):
    if(i == 0): continue
    input_string += "," + str(p_array[index_arr[i]])
  input_string = input_string[1:]
  
  # stim allows us to input noise channels here 
  
  # took me hours to figure out that pauli channel and stim.paulistring.iter_all() are in different orders??!?!?
  # genuinely medically fascinating on their behalf
  
  c = stim.Circuit(f"""
    PAULI_CHANNEL_2({input_string}) 0 1
    """)
  
  c.append("CNOT",[0,1])
  
  pauli_string,prop_pauli = ACES.genInitialPaulis(c.without_noise())
  
  circuits = ACES.prepare(c,pauli_string,prop_pauli)
  aces_result = ACES.layer_sampler(circuits,pauli_string,prop_pauli,4096)
  
  print("Eigenvalue from equation 20:",aces_result)
  
  # equation 15
  
  for i,loop_pauli in enumerate(stim.PauliString.iter_all(2)):
    if loop_pauli == pauli_string:
      epsilon = 0.05
      eq_14_result = ev_array[i]
      print("Eigenvalue from equation 14:",eq_14_result)
      assert aces_result < (eq_14_result+epsilon) and aces_result > (eq_14_result-epsilon)
