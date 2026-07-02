from sage.modular.etaproducts import qexp_eta

# TODO: weird things happen when n >> prec but it doesn't interfere with the proofs

PRECISION = 10

R.<q> = PuiseuxSeriesRing(QQ)

Pol_R.<X,Y,Z> = R[]

def eta_qexp(n = 1, prec = PRECISION):

    return q**(n/24)*(qexp_eta(ZZ[['l']], ceil(prec / n))(q**n))
    
#useless atm
def weber_f(n = 1, prec = PRECISION):

    return eta_qexp(n, prec)**2/(eta_qexp(n/2, prec)*eta_qexp(2*n, prec))

def x_6(n = 1, prec = PRECISION):
    
    return eta_qexp(2*n, prec)*eta_qexp(3*n, prec)**3/(eta_qexp(1*n, prec)*eta_qexp(6*n, prec)**3)

def y_6(n = 1, prec = PRECISION):
    
    return eta_qexp(2*n, prec)**4*eta_qexp(3*n, prec)**2/(eta_qexp(1*n, prec)**2*eta_qexp(6*n, prec)**4)

def lambda_3(n = 1, prec = PRECISION):
    
    return (eta_qexp(1/3*n, prec)**3/eta_qexp(3*n, prec)**3) +3

def y_6241(n = 1, prec = PRECISION):
    
    return (eta_qexp(1*n, prec)**6/eta_qexp(3*n, prec)**6)

def x_6181(n = 1, prec = PRECISION):
    
    return (eta_qexp(1*n, prec)**8/eta_qexp(2*n, prec)**8)

def y_6181(n = 1, prec = PRECISION):
    
    return (eta_qexp(1/2*n, prec)**8/eta_qexp(2*n, prec)**8) + 8
    
def gamma_2(n = 1, prec = PRECISION):
    
    return E_4(n,prec)/eta_qexp(n,prec)**8 
 
def gamma_3(n = 1, prec = PRECISION):
    
    return E_6(n,prec)/eta_qexp(n,prec)**12
                    
def s_6(n = 1, prec = PRECISION):
    
    return eta_qexp(n, prec)**5*eta_qexp(3*n, prec)/(eta_qexp(2*n, prec)*eta_qexp(6*n, prec)**5) +8

def s_3(n = 1, prec = PRECISION):
    
    return (eta_qexp(n, prec)**12/eta_qexp(3*n, prec)**12) +27
    
def s_2(n = 1, prec = PRECISION):
    
    return (eta_qexp(n, prec)**24/eta_qexp(2*n, prec)**24)

def E_4(n = 1, prec = PRECISION):
    
    return ModularForms(1, 4).basis()[0].q_expansion(ceil(prec / n))(q**n)

def E_6(n = 1, prec = PRECISION):
    
    return ModularForms(1, 6).basis()[0].q_expansion(ceil(prec / n))(q**n)
    
def delta(n = 1, prec = PRECISION):
    
    return ModularForms(1, 12).basis()[0].q_expansion(ceil(prec / n))(q**n)

def j(n = 1, prec = PRECISION):

    return j_invariant_qexp(ceil(prec / n))(q**n)