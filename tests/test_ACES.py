import stim
import ACES
def test_initial_paulis():
    c = stim.clifford_circuit()
    
    assert ACES.genInitialPaulis(c) == []
