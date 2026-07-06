// CHECK FOR PROP 3.5

Q<i> := CyclotomicField(6);

u:= i/2;

R<x> := PolynomialRing(Q); // x=lambda/nu
K<x> := FieldOfFractions(R);

l1 := -6^7*x^2;
l2 := 2*6^6*x^3 + 1;

f := l2/l1;

B := -432;
w1 := 2^9*3^4*B*x^2;
w2 := -2^9*3^3*B*x^3 + 1;

W := w2/w1;

Phi := u^2*x;

Phi_of_f := Evaluate(Phi,f); // Compute Phi(f)
W_of_Phi := Evaluate(W,Phi); // Compute W(Phi)

difference := Phi_of_f - W_of_Phi;

print difference; 

//////////////////////////////////////////////////////

//CHECK FOR PROP 3.4

C<A,B,v> := PolynomialRing(Rationals(),3);
U<A,B,v> := FieldOfFractions(C);

R<x> := PolynomialRing(U); // x=lambda/nu
K<x> := FieldOfFractions(R);


w1 := 2^12*3^3*A^2*x^3 + 2^9*3^4*B*x^2 - 2^6*3^2*A*x;
w2 := -2^9*3^3*B*x^3 + 2^6*3^2*A*x^2 + 1;

W := w2/w1;

AA := v^4*A;
BB := v^6*B;

f1 := 2^12*3^3*AA^2*x^3 + 2^9*3^4*BB*x^2 - 2^6*3^2*AA*x;
f2 := -2^9*3^3*BB*x^3 + 2^6*3^2*AA*x^2 + 1;

WW := f2/f1;

Phi := v^-2*x;

Phi_of_W := Evaluate(Phi,W); // Compute Phi(W)
WW_of_Phi := Evaluate(WW,Phi); // Compute WW(Phi)

difference := Phi_of_W - WW_of_Phi;
num := R ! Numerator(difference);

print difference;
