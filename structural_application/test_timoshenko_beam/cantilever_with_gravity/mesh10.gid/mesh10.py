# Cantilever beam under uniform distributed load (gravity)
# Ref: https://www.engineeringtoolbox.com/cantilever-beams-d_1848.html
##################################################################
import sys
import os
import math
import time as time_module
##################################################################
import mesh10_include
from mesh10_include import *
##################################################################
###  SIMULATION  #################################################
start_time = time_module.time()
##################################################################

def main(output=True, logging=True):
    model = mesh10_include.Model('mesh10',os.getcwd()+"/",os.getcwd()+"/",logging=logging)
    model.InitializeModel()

    tol = 1.0e-6
    for node in model.model_part.Nodes:
        if abs(node.X0) < tol:
            node.Fix(DISPLACEMENT_X)
            node.Fix(DISPLACEMENT_Y)
            node.Fix(ROTATION_Z)
        if abs(node.X0 - 1.0) < tol:
            tip_node = node
        if abs(node.X0 - 0.0) < tol:
            origin_node = node
        node.Fix(DISPLACEMENT_Z)
        node.Fix(ROTATION_X)
        node.Fix(ROTATION_Y)

    time = 1.0
    model.Solve(time, 0, 0, 0, 0)
    if output:
        model.WriteOutput(time)

    variable_transfer_util = VariableTransferUtility()
    variable_transfer_util.TransferVariablesToNodes(model.model_part, MOMENT)
    variable_transfer_util.TransferVariablesToNodes(model.model_part, FORCE)

    print("-----------------")
    print("Deflection at tip node: %.16e" % (tip_node.GetSolutionStepValue(DISPLACEMENT_Y)))
    print("Rotation at tip node: %.16e" % (tip_node.GetSolutionStepValue(ROTATION_Z)))
    print("Shear force at origin node: %.16e" % (origin_node.GetSolutionStepValue(FORCE_Y)))
    print("Shear force at tip node: %.16e" % (tip_node.GetSolutionStepValue(FORCE_Y)))
    print("Moment at origin node: %.16e" % (origin_node.GetSolutionStepValue(MOMENT_Z)))
    print("Moment at tip node: %.16e" % (tip_node.GetSolutionStepValue(MOMENT_Z)))
    print("-----------------")

    ## accurate solution
    L = tip_node.X0
    E = model.model_part.Properties[1].GetValue(YOUNG_MODULUS)
    nu = model.model_part.Properties[1].GetValue(POISSON_RATIO)
    I = model.model_part.Properties[1].GetValue(INERTIA_Y)
    A_y = model.model_part.Properties[1].GetValue(AREA_Y)
    G = E / (2*(1+nu))
    rho = model.model_part.Properties[1].GetValue(DENSITY)
    g = model.model_part.Properties[1].GetValue(GRAVITY)[1]
    A = model.model_part.Properties[1].GetValue(AREA)
    f = rho*A*g
    d = f*L**4/(8*E*I) + f*L**2/(2*G*A_y)    # Timoshenko: bending + shear
    r = f*L**3/(6*E*I)                       # no shear term in the rotation
    print("Correct deflection: %.16e" % (d))
    print("Deflection error: %.16e" % (d - tip_node.GetSolutionStepValue(DISPLACEMENT_Y)))
    print("Correct rotation: %.16e" % (r))
    print("Rotation error: %.16e" % (r - tip_node.GetSolutionStepValue(ROTATION_Z)))
    print("-----------------")
    for node in model.model_part.Nodes:
        print("moment at node %d, X = %.6e: %.16e" % (node.Id, node.X0, node.GetSolutionStepValue(MOMENT_Z)))
        print(" shear force at node %d: %.16e" % (node.Id, node.GetSolutionStepValue(FORCE_Y)))

    print("-----------------")

    return model

def test():
    model = main(output=False, logging=False)

    ######### pytesting results #########

    tol = 1.0e-6
    for node in model.model_part.Nodes:
        if abs(node.X0 - 1.0) < tol:
            tip_node = node

    L = tip_node.X0
    E = model.model_part.Properties[1].GetValue(YOUNG_MODULUS)
    nu = model.model_part.Properties[1].GetValue(POISSON_RATIO)
    I = model.model_part.Properties[1].GetValue(INERTIA_Y)
    A_y = model.model_part.Properties[1].GetValue(AREA_Y)
    G = E / (2*(1+nu))
    rho = model.model_part.Properties[1].GetValue(DENSITY)
    g = model.model_part.Properties[1].GetValue(GRAVITY)[1]
    A = model.model_part.Properties[1].GetValue(AREA)
    ne = len(model.model_part.Elements)
    h = 1.0 / ne
    f = rho*A*g
    d_ref = f*L**4/(8*E*I) + f*L**2/(2*G*A_y)    # Timoshenko: bending + shear
    r_ref = f*L**3/(6*E*I) + f*L*h**2/(12*E*I)   # account for element length

    d = tip_node.GetSolutionStepValue(DISPLACEMENT_Y)
    r = tip_node.GetSolutionStepValue(ROTATION_Z)

    print("d = %.16e, d_ref = %.16e, diff = %.16e" % (d, d_ref, d - d_ref))
    print("r = %.16e, r_ref = %.16e, diff = %.16e" % (r, r_ref, r - r_ref))

    assert(abs(d - d_ref) < 1e-14)
    assert(abs(r - r_ref) < 1e-13)

    for elem in model.model_part.Elements:
        p_list = elem.GetValuesOnIntegrationPoints(INTEGRATION_POINT_GLOBAL_IN_REFERENCE_CONFIGURATION, model.model_part.ProcessInfo)
        m_list = elem.GetValuesOnIntegrationPoints(MOMENT, model.model_part.ProcessInfo)
        q_list = elem.GetValuesOnIntegrationPoints(FORCE, model.model_part.ProcessInfo)

        for i in range(0, len(p_list)):
            x = p_list[i][0]
            q = q_list[i][1]
            m = m_list[i][2]
            q_ref = f*(1.0-x)
            m_ref = 0.5*f*(1.0-x)**2
            print("x = %.6e, q = %.16e, m = %.16e, ref q = %.16e, ref m = %.16e, diff q = %.3e, diff m = %.3e" % (x, q, m, q_ref, m_ref, q-q_ref, m-m_ref))
            assert(abs(q - q_ref) < 1e-10)
            assert(abs(m - m_ref) < 1e-10)

    #####################################
    print("Test passed")

def tag():
    tags = "beam,bernoulli"
    return tags

def print_tag():
    print("Tag(s): " + tag())

if __name__ == '__main__':
    if len(sys.argv) > 1:
        globals()[sys.argv[1]]() # allow to run test externally by python name.py test
    else:
        main(output=False, logging=True)

##################################################################
###  END OF SIMULATION  ##########################################
end_time = time_module.time()
print("Calculation time: " + str(end_time - start_time) + " s")
timer = Timer()
print(timer)
##################################################################
