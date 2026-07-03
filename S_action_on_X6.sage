load("modular_functions.sage")

# the goal is to prove that (x6, y6) + S(x6,y6) = (2,3)

#TODO evaluate the correct precision in terms of the strum bound
# sturm bound coefficient |SL : Gamma(6)|
m = 6**3*(1- 1/4)*(1- 1/9)
weight = 14
precision = floor(m*weight/12)

def Sx_6(n = 1, prec = PRECISION):
    
    return 2*eta_qexp(n/2, prec)*eta_qexp(n/3, prec)**3/(eta_qexp(n/1, prec)*eta_qexp(n/6, prec)**3)

def Sy_6(n = 1, prec = PRECISION):
    
    return 3*eta_qexp(n/2, prec)**4*eta_qexp(n/3, prec)**2/(eta_qexp(n/1, prec)**2*eta_qexp(n/6, prec)**4)


ang_coeff = (y_6(1, precision) - Sy_6(1, precision))/(x_6(1, precision) - Sx_6(1, precision))

x3 = ang_coeff**2 - x_6(1, precision) - Sx_6(1, precision)
y3 = ang_coeff*(x_6(1, precision) - x3) - y_6(1, precision)

print(delta(1, precision)**weight*(x3-2), delta(1, precision)**weight*(y3-3))