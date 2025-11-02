from py_ecc.bn128.bn128_curve import G1, G2, multiply, add, curve_order
from py_ecc.bn128.bn128_pairing import pairing
import numpy as np

def lincomb_G1(row, vec):
    acc = None
    for c, P in zip(row, vec):
        k = int(c) % curve_order # for negative numbers
        if k != 0:
            term = multiply(P, k)
            acc = term if acc is None else add(acc, term)
    return acc

def lincomb_G2(row, vec):
    acc = None
    for c, Q in zip(row, vec):
        k = int(c) % curve_order # for negative numbers
        if k != 0:
            term = multiply(Q, k)
            acc = term if acc is None else add(acc, term)
    return acc

def lincomb_G12(row, vec):
    acc = None
    for c, R in zip(row, vec):
        k = int(c) % curve_order # for negative numbers
        if k != 0:
            term = R ** k  # exponentiation in FQ12
            acc = term if acc is None else acc * term  # multiplication in FQ12
    return acc

# in this example we will have a zk proof that the prover has
# a witness vector that satisfies the equation x^3 + 5x + 5 = y
def example1(witness_vector_g1, witness_vector_g2):
    
    witness_vector_g1_to_g12 = np.array([pairing(G2, p) for p in witness_vector_g1], dtype=object)
    witness_vector_g2_to_g12 = np.array([pairing(p, G1) for p in witness_vector_g2], dtype=object)
    # element-wise comparison of pairings
    if not all(a == b for a, b in zip(witness_vector_g1_to_g12, witness_vector_g2_to_g12)):
        raise AssertionError("pairing mismatch between witness vectors")

    L = np.array([[0,1,0,0],
                  [0,1,0,0]], dtype=object)
    R = np.array([[0,1,0,0],
                  [0,0,0,1]], dtype=object)
    O = np.array([[0,0,0,1],
                  [-5,-5,1,0]], dtype=object)
    calculated_l = np.array([lincomb_G1(row, witness_vector_g1) for row in L], dtype=object)
    calculated_r = np.array([lincomb_G2(row, witness_vector_g2) for row in R], dtype=object)
    l_paired_with_r = [pairing(r, l) for l, r in zip(calculated_l, calculated_r)]



    # both of these methods to calcuated O should give the same result

    # calculated_o_points = [lincomb_G1(row, witness_vector_g1) for row in O]
    # calculated_o = [pairing(G2, p) for p in calculated_o_points]


    calculated_o = [lincomb_G12(row, witness_vector_g1_to_g12) for row in O]


    if not all(a == b for a, b in zip(l_paired_with_r, calculated_o)):
        raise AssertionError("pairing mismatch in equation check")
    
    print("ZK proof successful!")




def example1_test(x = 1, y = 11):
    "here the witness vector is [1,x,y,v] where v=x*x"
    v = x**2
    witness_vector_g1 =np.array([
        multiply(G1, 1),
       multiply(G1, x),
        multiply(G1, y),
        multiply(G1, v)
    ], dtype=object)

    witness_vector_g2 =np.array([
        multiply(G2, 1),
       multiply(G2, x),
        multiply(G2, y),
        multiply(G2, v)
    ], dtype=object)

    example1(witness_vector_g1, witness_vector_g2)



example1_test()