##################################################################
import sys
import os
import math
import time as time_module
##################################################################
##################################################################
import mesh_1_q9_include
from mesh_1_q9_include import *
##################################################################
###  SIMULATION  #################################################
start_time = time_module.time()
##################################################################

def main(output=True, logging=True, to_continue=True):
    model = mesh_1_q9_include.Model('mesh_1_q9',os.getcwd()+"/",os.getcwd()+"/",logging=logging)
    model.InitializeModel()

    ## boundary condition
    tol = 1.0e-6
    for node in model.model_part.Nodes:
        if abs(node.X0 - 200.0) < tol and abs(node.Y0 + 10.0) < tol:
            node.Fix(DISPLACEMENT_X)
            node.Fix(DISPLACEMENT_Y)
        if abs(node.X0 - 420.0) < tol and abs(node.Y0) < tol:
            node.Fix(DISPLACEMENT_Y)

    load_node_1 = model.model_part.Nodes[model.layer_nodes_sets['load_1'][0]]
    load_node_2 = model.model_part.Nodes[model.layer_nodes_sets['load_2'][0]]
    measured_nodes = [load_node_1, load_node_2]

    ## create point load
    model.model_part.CreateNewCondition("PointForce2D", 1, [load_node_1.Id], model.model_part.Properties[1])
    model.model_part.CreateNewCondition("PointForce2D", 2, [load_node_2.Id], model.model_part.Properties[1])
    # print(model.model_part)

    ## callback function to set external load
    def SetLoad(model_part, lmbda):
        P = -1.0e3
        load_node_1.SetSolutionStepValue(FORCE_X, 0.0)
        load_node_1.SetSolutionStepValue(FORCE_Y, lmbda*P*10.0/11)
        load_node_2.SetSolutionStepValue(FORCE_X, 0.0)
        load_node_2.SetSolutionStepValue(FORCE_Y, lmbda*P/11)

    model.solver.solver.set_load_callback = SetLoad

    ## initialization
    time = 0.0
    model.SolveModel(time)

    if logging:
        ifile = open("Disp_Reaction.txt", 'w')

        ifile.write('node\tdx\tdy\tdz\trx\try\trz\n')
        for node in measured_nodes:
            dx = node.GetSolutionStepValue(DISPLACEMENT_X)
            dy = node.GetSolutionStepValue(DISPLACEMENT_Y)
            dz = node.GetSolutionStepValue(DISPLACEMENT_Z)
            rx = node.GetSolutionStepValue(REACTION_X)
            ry = node.GetSolutionStepValue(REACTION_Y)
            rz = node.GetSolutionStepValue(REACTION_Z)
            ifile.write(str(node.Id) + '\t' + str(dx) + '\t' + str(dy) + '\t' + str(dz) + '\t' + str(rx) + '\t' + str(ry) + '\t' + str(rz) + '\n')
        ifile.write('\n')
        ifile.flush()

    ## loading
    step_list = []
    for i in range(0, 3): #1.5
        step_list.append([10, 0.05]) # 0.5
    step = 0
    cnt_list = 0
    for tmp in step_list:
        nsteps = tmp[0]
        model.solver.solver.arc_length_control_process.GetConstraint().SetRadius(tmp[1])
        delta_time = tmp[1]
        for i in range(0, nsteps):
            time += delta_time
            step += 1

            print("Loading step " + str(step) + ", time " + str(time) + " started")
            model.SolveModel(time)
            if output:
                model.WriteOutput(time)
            print("Loading step " + str(step) + ", time " + str(time) + " completed")

            if logging:
                ifile.write('node\tdx\tdy\tdz\trx\try\trz\n')
                for node in measured_nodes:
                    dx = node.GetSolutionStepValue(DISPLACEMENT_X)
                    dy = node.GetSolutionStepValue(DISPLACEMENT_Y)
                    dz = node.GetSolutionStepValue(DISPLACEMENT_Z)
                    rx = node.GetSolutionStepValue(REACTION_X)
                    ry = node.GetSolutionStepValue(REACTION_Y)
                    rz = node.GetSolutionStepValue(REACTION_Z)
                    ifile.write(str(node.Id) + '\t' + str(dx) + '\t' + str(dy) + '\t' + str(dz) + '\t' + str(rx) + '\t' + str(ry) + '\t' + str(rz) + '\n')
                ifile.write('\n')
                ifile.flush()

        cnt_list += 1

    # sys.exit(0)

    print("### loading using energy release control ###")
    new_arc_length_control_process = ArcLengthControlProcess(ArcLengthLoadControlEnergyReleaseConstraint(1.0e-1))
    model.solver.solver.SetArcLengthControlProcess(new_arc_length_control_process)

    step_list = []
    step_list.append([50, 5.0, 0])
    cnt_list = 0
    for tmp in step_list:
        nsteps = tmp[0]
        delta_time = tmp[1]
        model.solver.solver.arc_length_control_process.GetConstraint().SetRadius(tmp[1])
        if len(tmp) > 2:
            model.solver.solver.arc_length_control_process.SetForcedMode(tmp[2])
        else:
            model.solver.solver.arc_length_control_process.SetForcedMode(0)
        for i in range(0, nsteps):
            time += delta_time
            step += 1

            print("Loading step " + str(step) + ", time " + str(time) + " started")
            model.SolveModel(time)
            if output:
                model.WriteOutput(time)
            print("Loading step " + str(step) + ", time " + str(time) + " completed")

            if logging:
                ifile.write('node\tdx\tdy\tdz\trx\try\trz\n')
                for node in measured_nodes:
                    dx = node.GetSolutionStepValue(DISPLACEMENT_X)
                    dy = node.GetSolutionStepValue(DISPLACEMENT_Y)
                    dz = node.GetSolutionStepValue(DISPLACEMENT_Z)
                    rx = node.GetSolutionStepValue(REACTION_X)
                    ry = node.GetSolutionStepValue(REACTION_Y)
                    rz = node.GetSolutionStepValue(REACTION_Z)
                    ifile.write(str(node.Id) + '\t' + str(dx) + '\t' + str(dy) + '\t' + str(dz) + '\t' + str(rx) + '\t' + str(ry) + '\t' + str(rz) + '\n')
                ifile.write('\n')
                ifile.flush()

        cnt_list += 1

        if to_continue and cnt_list == len(step_list):
            cont = input("Do you want to continue (y/n)?")
            if cont == "y":
                tmp = input("Please give the values to continue [nsteps, radius]:")
                step_list.append(tmp)
            else:
                print("Analysis is completed")

    if logging:
        ifile.close()

    return model

def tag():
    tags = ""
    return tags

def print_tag():
    print("Tag(s): " + tag())

def test():
    model = main(logging=False, output=False, to_continue=False)

    load_node_1 = model.model_part.Nodes[model.layer_nodes_sets['load_1'][0]]
    load_node_2 = model.model_part.Nodes[model.layer_nodes_sets['load_2'][0]]

    dy1 = load_node_1.GetSolutionStepValue(DISPLACEMENT_Y)
    ry1 = load_node_1.GetSolutionStepValue(REACTION_Y)
    print("dy1 = %.16e, ry1 = %.16e" % (dy1, ry1))
    dy1_ref = -5.5996768433527605e-02
    ry1_ref = -3.6738396966725377e+03
    assert(abs(dy1 - dy1_ref) < 1e-13)
    assert(abs(ry1 - ry1_ref) < 1e-10)

    dy2 = load_node_2.GetSolutionStepValue(DISPLACEMENT_Y)
    ry2 = load_node_2.GetSolutionStepValue(REACTION_Y)
    print("dy2 = %.16e, ry2 = %.16e" % (dy2, ry2))
    dy2_ref = -7.2879947323347030e-02
    ry2_ref = -3.6738396966735530e+02
    assert(abs(dy2 - dy2_ref) < 1e-13)
    assert(abs(ry2 - ry2_ref) < 1e-11)

    ########################
    print("Test passed")

if __name__ == '__main__':
    if len(sys.argv) > 1:
        globals()[sys.argv[1]]() # allow to run test externally by python name.py test
    else:
        main(logging=True, output=False, to_continue=False)

##################################################################
###  END OF SIMULATION  ##########################################
end_time = time_module.time()
print("Calculation time: " + str(end_time - start_time) + " s")
timer = Timer()
print(timer)
##################################################################
