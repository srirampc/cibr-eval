using NetworkInference
data_file  = "/nv/hswarm1/schockalingam6/data2/CIBR/datasets/simulated/gnw2K.tsv"  
nodes = get_nodes(data_file)
inferred_network = InferredNetwork(PIDCNetworkInference(), nodes)
write_network_file("/nv/hswarm1/schockalingam6/data2/CIBR/output/pidc/simulated.txt", inferred_network)
