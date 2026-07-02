load("modular_functions.sage")

# the goal is to prove that (x6, y6) + S(x6,y6) = (2,3)

def Sx_6(n = 1, prec = PRECISION):
    
    return 2*eta_qexp(n/2, prec)*eta_qexp(n/3, prec)**3/(eta_qexp(n/1, prec)*eta_qexp(n/6, prec)**3)

def Sy_6(n = 1, prec = PRECISION):
    
    return 3*eta_qexp(n/2, prec)**4*eta_qexp(n/3, prec)**2/(eta_qexp(n/1, prec)**2*eta_qexp(n/6, prec)**4)


ang_coeff = (y_6() - Sy_6())/(x_6() - Sx_6())

x3 = ang_coeff**2 - x_6() - Sx_6()
y3 = ang_coeff*(x_6() - x3) - y_6()

print(x3, y3)