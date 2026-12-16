"""Symbolic check of the reduced momentum equations against the corrected
Reiner-Rivlin disk equations of Noor-e-Sakha and Mustafa (2025).

Units rho = Omega = nu = 1, stress = A1 + K A1^2, velocity field
v = (xF - yG, yF + xG, H(z)) with H' = -2F.  Prints the radial and axial
momentum residuals and the mapped two-disk equations.
"""
import sympy as sp

x, y, z, K, r2 = sp.symbols("x y z K r2", real=True)
F, G, H = (sp.Function(n)(z) for n in "FGH")
v = sp.Matrix([x * F - y * G, y * F + x * G, H])
X = [x, y, z]
L = sp.Matrix(3, 3, lambda i, j: sp.diff(v[i], X[j]))
A1 = L + L.T
T = A1 + K * A1 * A1
div = sp.Matrix([sum(sp.diff(T[i, j], X[j]) for j in range(3)) for i in range(3)])
conv = sp.Matrix([sum(v[j] * sp.diff(v[i], X[j]) for j in range(3)) for i in range(3)])
res = conv - div                      # equals -grad p
sub = {H.diff(z, 2): -2 * F.diff(z), H.diff(z): -2 * F}

# axial: coefficient of r^2 in -dp/dz
axial = sp.expand(res[2].subs({x: sp.sqrt(r2), y: 0}).subs(sub))
c2 = sp.simplify(axial.coeff(r2, 1))
print("axial r^2 coefficient of -p_z:", c2)

# radial: -p_r / r
radial = sp.simplify(res[0].subs(y, 0).subs(sub) / x)
print("radial -p_r/r:", sp.expand(radial))

# two-disk mapping: F = -H2'/2 (H2 of Noor-e-Sakha & Mustafa), LR -> K.
# Their Eq. (11) with Lambda constant reads
#   (1-2KF)F'' = F^2 - G^2 + H F' - K(F'^2 - G'^2) + Lambda/4.
Lam = sp.symbols("Lambda")
theirs = F**2 - G**2 + H * F.diff(z) - K * (F.diff(z)**2 - G.diff(z)**2) + Lam / 4
p_r_over_r = sp.symbols("pr")
# compatible closure: p_r / r = 2K (F'^2 + G'^2)  <=>  Lambda/4 = 2K (F'^2 + G'^2)
ours = F**2 - G**2 + H * F.diff(z) + K * (F.diff(z)**2 + 3 * G.diff(z)**2)
print("difference ours - theirs (Lambda=0):", sp.simplify(ours - theirs.subs(Lam, 0)))
