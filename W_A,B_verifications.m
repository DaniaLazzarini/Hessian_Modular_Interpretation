U<A,B> := PolynomialRing(Rationals(), 2);
F<A,B> := FieldOfFractions(U);

C<c11,c12,c21,c22> := PolynomialRing(F, 4);

R<x> := PolynomialRing(C);
K<x> := FieldOfFractions(R);

f := (6*x) / (x^3 - 2);


// generic alpha and beta
alpha := 2^12 * 3^3 * A^2 * x^3 + 2^9 * 3^4 * B * x^2 - 2^6 * 3^2 * A * x;
beta  := -2^9 * 3^3 * B * x^3 + 2^6 * 3^2 * A * x^2 + 1;

// generic M
M := (c11*x + c12) / (c21*x + c22);

W := beta / alpha;

W_di_M := Evaluate(W, M); // Compute W(M(x))
M_di_f := Evaluate(M, f); // Compute M(f(x))

print "=== COMPOSITIONS ===";
print "W(M(x)) =";
print W_di_M;
print "\nM(f(x)) =";
print M_di_f;
print "=============================\n";

/*
EQUATIONS FOR S
*/
// W(M(x)) = M(f(x)) is equal to W(M(x)) - M(f(x)) = 0
difference := W_di_M - M_di_f;

num := R ! Numerator(difference);

eq_S := Coefficients(num);

print "=== POLYS IN S ===";
for i := 1 to #eq_S do
    print "Coeff of x^", i-1, ":";
    print eq_S[i];
    print "------------------------------------------------";
end for;

S := Scheme(ProjectiveSpace(C), [
    2*c12^4 + B/A^2*c12^3*c22 - 1/48/A*c12^2*c22^2 - 1/55296/A^2*c22^4,
    -12*c11^2*c12^2 - 3*B/A^2*c11^2*c12*c22 + 1/48/A*c11^2*c22^2 -
    3*B/A^2*c11*c12^2*c21 + 1/12/A*c11*c12*c21*c22 + 1/48/A*c12^2*c21^2 +
    1/9216/A^2*c21^2*c22^2,
    -16*c11^3*c12 - 2*B/A^2*c11^3*c22 - 6*B/A^2*c11^2*c12*c21 + 1/12/A*c11^2*c21*c22
    + 1/12/A*c11*c12*c21^2 - c12^4 - 1/2*B/A^2*c12^3*c22 + 1/96/A*c12^2*c22^2 +
    1/6912/A^2*c21^3*c22 + 1/110592/A^2*c22^4,
    -6*c11^4 - 3*B/A^2*c11^3*c21 + 1/16/A*c11^2*c21^2 - 3*c11*c12^3 -
    9/8*B/A^2*c11*c12^2*c22 + 1/64/A*c11*c12*c22^2 - 3/8*B/A^2*c12^3*c21 +
    1/64/A*c12^2*c21*c22 + 1/18432/A^2*c21^4 + 1/36864/A^2*c21*c22^3,
    -3*c11^2*c12^2 - 3/4*B/A^2*c11^2*c12*c22 + 1/192/A*c11^2*c22^2 -
    3/4*B/A^2*c11*c12^2*c21 + 1/48/A*c11*c12*c21*c22 + 1/192/A*c12^2*c21^2 +
    1/36864/A^2*c21^2*c22^2,
    -c11^3*c12 - 1/8*B/A^2*c11^3*c22 - 3/8*B/A^2*c11^2*c12*c21 +
    1/192/A*c11^2*c21*c22 + 1/192/A*c11*c12*c21^2 + 1/110592/A^2*c21^3*c22
]);

/*
So the points of S correspond to the matrices that conjugate W_{A,B} into the standard form 6x/(x^3−2).
S is not irreducible: I compute its connected components, the first of which corresponds to singular matrices. The key point is that there is also another connected component, which is zero-dimensional and therefore, in particular, non-empty.
*/

ic := IrreducibleComponents(S);
S := ic[2];
Dimension(S); //it’s 0

//CHECK for the case A=0, B≠0

P<z> := PolynomialRing(Rationals());
K_cubic<w2> := NumberField(z^3 - 2);
U<A,B> := PolynomialRing(K_cubic, 2);
F<A,B> := FieldOfFractions(U);

R<x> := PolynomialRing(F);
K<x> := FieldOfFractions(R);

f := (6*x) / (x^3 - 2);

B := 1/(2^9 * 3^3);
alpha := 2^9 * 3^4 * B * x^2;
beta  := -2^9 * 3^3 * B * x^3 + 1;

M := w2/x;

W := beta / alpha;

W_di_M := Evaluate(W, M); // Compute W(M(x))
M_di_f := Evaluate(M, f); // Compute M(f(x))

/*
EQUATIONS FOR S
*/
// W(M(x)) = M(f(x)) is equal to W(M(x)) - M(f(x)) = 0
difference := W_di_M - M_di_f;

print difference; // it’s 0

//CHECK for the case A≠0, B=0

K_base<r3> := QuadraticField(3);
c22 := r3;
c21 := -1/2 * (r3 + 1) * c22;
c12_square := 2*r3 + 3;

P<z> := PolynomialRing(K_base);
K_ext<r_nested> := ExtensionField<K_base, z | z^2 - c12_square>;

c12 := r_nested;
c11 := -1/2 * (-(K_ext!r3) + 1) * c12;

// bring c22 and c21 in the extended field
c22_ext := K_ext ! c22;
c21_ext := K_ext ! c21;

R<x> := PolynomialRing(K_ext);
K<x> := FieldOfFractions(R);

print "=== COORDINATES ===";
print "c11 =", c11;
print "c12 =", c12;
print "c21 =", c21_ext;
print "c22 =", c22_ext;
print "=================================";

A := 1/(2^6*3);

alpha := 2^12 * 3^3 * A^2 * x^3 - 2^6 * 3^2 * A * x;
beta := 2^6 * 3^2 * A * x^2 + 1;
W := beta / alpha;

M := (c11*x + c12) / (c21_ext*x + c22_ext);

f := (6*x) / (x^3 - 2);

W_di_M := Evaluate(W, M); // Calcola W(M(x))
M_di_f := Evaluate(M, f); // Calcola M(f(x))

difference := W_di_M - M_di_f;

print difference;