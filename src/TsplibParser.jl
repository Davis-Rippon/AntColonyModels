using TSPLIB

export read_tsp

# Reads TSP example from TSPLIB 
function read_tsp(code::String)
    return readTSPLIB(Symbol(code))
end
