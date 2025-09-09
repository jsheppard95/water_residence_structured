with open("results_angles/rt_quantile_table.csv", "r") as fin:
    with open("results_angles/rt_quantile_table_out.csv", "w") as fout:
        header = fin.readline()
        fout.write(header)
        for line in fin:
            line_list = line.split(",")
            #print(line_list)
            line_list[0] = line_list[0].replace(" ang", "")
            line_list[0] = line_list[0].replace(" tetra", "")
            line_list[0] = line_list[0].replace(" icosa", "")
            #print(line_list)
            for entry in line_list[:-1]:
                fout.write(str(entry)+",")
            fout.write(str(line_list[-1]))