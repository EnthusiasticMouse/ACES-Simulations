import stim
import ACES
def test_initial_paulis():
    c = stim.Circuit()
    
    paulis = ACES.genInitialPaulis(c)

    assert paulis == stim.PauliString(0)

    
