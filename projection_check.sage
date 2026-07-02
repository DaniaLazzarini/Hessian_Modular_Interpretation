load("modular_functions.sage")

Pol_R.<X,Y,Z> = R[]


#TODO evaluate the correct precision in terms of the strum bound
# sturm bound coefficient |SL : Gamma(6)|
m = 6**3*(1- 1/4)*(1- 1/9)
# delta is a cusp for over SL, so it takes care of all the possible poles in the different cusps of our modular function
# all maier modular hauptmoduln have a single pole at 0 a single zero at inf
# all of our hauptmoduln exp
# this is an upper bound on the weight that we need to check it is exactly degree x_6 to j and we know that x_6 has a simple pole
weight = 24

precision = floor(m*weight/12)

def pi_x():

    return X,Z

def pi_y():

    return Y,Z

def M_3():

    return X**3, Z**3

def pi(k):

    return 4*Y**2 - k*Z**2, 4*Z**2

#
# 0 ---> EC homomorphism l
# 1 ---> l_x nice reduction component
# 2 ---> l_y nice reduction component
# 3 ---> l_(x^3) nice reduction component
#

def phi_sqrtm3_psi(k, index = 0):
    
    if index == 0: return  X*(X**3 +k*Z**3), Y*(X**3 - 2*k*Z**3), X**3*Z
    if index == 1: return  (X**3 +k*Z**3), X**2*Z
    if index == 2: return  Y*(4*Y**2 - 9*k*Z**2), Z*(4*Y**2 - k*Z**2)
    if index == 3: return  (X + k*Z)**3, X**2*Z

def phi_2_scalar_2(k, index = 0):
    
    if index == 0: return  16*X*Y*(X**3 -2*k*Z**3), 16*Y**4 + 72*k*Y**2*Z**2 - 27*k**2, 16*Y**3*Z
    if index == 1: return  4*X*(X**3 -2*k*Z**3), Z*(4*X**3 + k*Z**3)
    if index == 2: return  16*Y**4 + 72*k*Y**2*Z**2 - 27*k**2, 16*Y**3*Z
    if index == 3: return  64*X*(X - 2*k*Z)**3, Z*(4*X + k*Z)**3


M3_set = [[x_6, s_6], [lambda_3, s_3], [x_6181, s_2], [gamma_2, j]]
pi_k_set = [[y_6, s_6, 4], [y_6241, s_3, -108], [y_6181, s_2, 256], [gamma_3, j, -6912]]
phi_sqrtm3_psi_x_set = [[x_6, lambda_3, 4], [x_6181, gamma_2, 256]]
phi_sqrtm3_psi_y_set = [[y_6, y_6241, 4], [y_6181, gamma_3, 256]]
phi_sqrtm3_psi_xxx_set = [[s_6, s_3, 4], [s_2, j, 256]]
phi_2_scalar_2_x_set = [[x_6, x_6181, 4], [lambda_3, gamma_2,-108]]
phi_2_scalar_2_y_set = [[y_6, y_6181, 4], [y_6241, gamma_3, -108]]
phi_2_scalar_2_xxx_set = [[s_6, s_2, 4], [s_3, j, -108]]


print("M_3 projection test:")
print([delta(1, precision)**weight*(x[1](1, precision)- M_3()[0](x[0](1, precision),1,1)/M_3()[1](x[0](1, precision),1,1)) for x in M3_set])
print("pi_k projection test:")
print([delta(1, precision)**weight*(x[1](1, precision)- pi(x[2])[0](1,x[0](1, precision),1)/pi(x[2])[1](1,x[0](1, precision),1)) for x in pi_k_set])
print("phi_sqrtm3_psi_k,x projection test:")
print([delta(1, precision)**weight*(x[1](1, precision)- phi_sqrtm3_psi(x[2],1)[0](x[0](1, precision),1,1)/phi_sqrtm3_psi(x[2],1)[1](x[0](1, precision),1,1)) for x in phi_sqrtm3_psi_x_set])
print("phi_sqrtm3_psi_k,y projection test:")
print([delta(1, precision)**weight*(x[1](1, precision)- phi_sqrtm3_psi(x[2],2)[0](1,x[0](1, precision),1)/phi_sqrtm3_psi(x[2],2)[1](1,x[0](1, precision),1)) for x in phi_sqrtm3_psi_y_set])
print("phi_sqrtm3_psi_k,x^3 projection test:")
print([delta(1, precision)**weight*(x[1](1, precision)- phi_sqrtm3_psi(x[2],3)[0](x[0](1, precision),1,1)/phi_sqrtm3_psi(x[2],3)[1](x[0](1, precision),1,1)) for x in phi_sqrtm3_psi_xxx_set])
print("phi_2_scalar_2_k,x projection test:")
print([delta(1, precision)**weight*(x[1](1, precision)- phi_2_scalar_2(x[2],1)[0](x[0](1, precision),1,1)/phi_2_scalar_2(x[2],1)[1](x[0](1, precision),1,1)) for x in phi_2_scalar_2_x_set])
print("phi_sqrtm3_psi_k,y projection test:")
print([delta(1, precision)**weight*(x[1](1, precision)- phi_2_scalar_2(x[2],2)[0](1,x[0](1, precision),1)/phi_2_scalar_2(x[2],2)[1](1,x[0](1, precision),1)) for x in phi_2_scalar_2_y_set])
print("phi_sqrtm3_psi_k,x^3 projection test:")
print([delta(1, precision)**weight*(x[1](1, precision)- phi_2_scalar_2(x[2],3)[0](x[0](1, precision),1,1)/phi_2_scalar_2(x[2],3)[1](x[0](1, precision),1,1)) for x in phi_2_scalar_2_xxx_set])