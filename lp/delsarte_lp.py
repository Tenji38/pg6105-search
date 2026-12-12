# delsarte_lp.py
# Delsarte's linear programming bound for the lines of a pg(6,10,5) (Proposition 6.1 of the paper).
#  1. Enumerate the 135135 perfect matchings of K14; the class (relation) of a pair is the cycle type
#     of their union, a partition of 7.
#  2. Count the valencies and the intersection numbers p_ij^k by brute force.
#  3. Get the eigenmatrix P from the intersection matrices, then Q (multiplicities checked against
#     the dimensions of the irreducible representations of S_14 indexed by 2*mu, by the hook length formula).
#  4. LP: maximize 1 + sum a_i over the 8 classes in which two lines share at most one edge,
#     with a_i >= 0 and 1 + sum_i a_i P[s][i] / n_i >= 0 for every nontrivial eigenspace s.
#     Repeat with a_(6,1), a_(4,2,1), a_(7) set to 0 one at a time, and all three at once.
#  5. Exact check: for these cases, for any two of the three, and for each of the other five relations,
#     rational primal and dual solutions are checked in exact arithmetic, and a certificate for the
#     bound 143 (three inequalities with rational multipliers) is checked.
# Requires: numpy, scipy (1.6 or later, for the HiGHS solver).   Usage: python3 delsarte_lp.py
import itertools, math
import numpy as np
from scipy.optimize import linprog

N = 14
def matchings(vs):
    if not vs:
        yield ()
        return
    v = vs[0]
    for w in vs[1:]:
        rest = tuple(x for x in vs if x not in (v, w))
        for m in matchings(rest):
            yield ((v, w),) + m

def partner(m):
    p = [0]*N
    for a, b in m:
        p[a] = b; p[b] = a
    return tuple(p)

def cls(p, q):
    seen = [False]*N; parts = []
    for s in range(N):
        if seen[s]: continue
        x = s; L = 0
        while True:
            seen[x] = True; y = p[x]; seen[y] = True; L += 1; x = q[y]
            if x == s: break
        parts.append(L)
    return tuple(sorted(parts, reverse=True))

def partitions(n, maxp=None):
    if maxp is None: maxp = n
    if n == 0:
        yield (); return
    for k in range(min(n, maxp), 0, -1):
        for r in partitions(n-k, k):
            yield (k,) + r

def hook_dim(lam):
    n = sum(lam); conj = [sum(1 for x in lam if x > j) for j in range(lam[0])]
    h = 1
    for i, li in enumerate(lam):
        for j in range(li):
            h *= (li - j - 1) + (conj[j] - i - 1) + 1
    return math.factorial(n) // h

M = [partner(m) for m in matchings(tuple(range(N)))]
print("number of perfect matchings:", len(M))
parts = list(partitions(7)); idx = {p: i for i, p in enumerate(parts)}; K = len(parts)
L0 = partner(((0,1),(2,3),(4,5),(6,7),(8,9),(10,11),(12,13)))
c0 = [idx[cls(L0, q)] for q in M]
n = np.bincount(c0, minlength=K)
print("valencies:"); [print("  ", parts[i], n[i]) for i in range(K)]
rep = [None]*K
for j, q in enumerate(M):
    if rep[c0[j]] is None: rep[c0[j]] = q
p = np.zeros((K, K, K))           # p[i][j][k] = p_ij^k
for k in range(K):
    for j, q in enumerate(M):
        p[c0[j], idx[cls(rep[k], q)], k] += 1
B = [p[i].T.copy() for i in range(K)]   # (B_i)[k][j] = p_ij^k
rng = np.random.default_rng(1)
C = sum(rng.standard_normal()*B[i] for i in range(K))
w, V = np.linalg.eig(C)
P = np.zeros((K, K))
for s in range(K):
    v = np.real(V[:, s]); t = np.argmax(abs(v))
    for i in range(K):
        P[s, i] = (B[i] @ v)[t] / v[t]
P = np.round(P, 6)

triv = [s for s in range(K) if np.allclose(P[s], n)][0]
Q = len(M) * np.linalg.inv(P)
ident = idx[(1,)*7]               # class of the identity relation (L = M)
m = np.round(Q[ident], 3)
dims = sorted(hook_dim(tuple(2*x for x in mu)) for mu in parts)
print("multiplicities:", sorted(m.tolist()))
print("hook dims of 2mu:", dims)
assert sorted(m.tolist()) == dims, "the multiplicities differ from the hook dimensions"
allowed = [i for i, pt in enumerate(parts) if i != ident and pt.count(1) <= 1]
def lp(zero=()):
    var = [i for i in allowed if parts[i] not in zero]
    A_ub = []; b_ub = []
    for s in range(K):
        if s == triv: continue
        A_ub.append([-P[s, i]/n[i] for i in var]); b_ub.append(1.0)
    res = linprog(c=[-1.0]*len(var), A_ub=A_ub, b_ub=b_ub, bounds=[(0, None)]*len(var), method="highs")
    if res.status != 0:
        raise RuntimeError("LP with %s set to 0 not solved: %s" % (zero, res.message))
    return 1 - res.fun, {parts[i]: round(float(x), 4) for i, x in zip(var, res.x)}
for z in [(), ((6,1),), ((4,2,1),), ((7,),), ((6,1),(4,2,1),(7,))]:
    val, sol = lp(z)
    print("LP max with", z, "= %.6f" % val)
    print("   one optimal inner distribution:", sol)

# ---------------------------------------------------------------- exact check
# The eigenvalues P[s][i] are integers.  Each LP above is checked exactly: a rational primal
# solution x and a rational dual solution y are taken from HiGHS, both are checked to be
# feasible in exact arithmetic, and their objective values are checked to be equal.
from fractions import Fraction

Pint = np.rint(P).astype(int)
assert np.allclose(P, Pint, atol=1e-6), "the eigenvalues are not integers"
mult = {s: int(round(m[s])) for s in range(K)}
omega = [[Fraction(int(Pint[s, i]), int(n[i])) for i in range(K)] for s in range(K)]
nontriv = [s for s in range(K) if s != triv]

def rat(v):
    return Fraction(float(v)).limit_denominator(10**6)

def lp_exact(zero=()):
    var = [i for i in allowed if parts[i] not in zero]
    A_ub = [[-P[s, i]/n[i] for i in var] for s in nontriv]
    res = linprog(c=[-1.0]*len(var), A_ub=A_ub, b_ub=[1.0]*len(nontriv),
                  bounds=[(0, None)]*len(var), method="highs")
    if res.status != 0:
        raise RuntimeError("LP with %s set to 0 not solved: %s" % (zero, res.message))
    x = [max(rat(v), Fraction(0)) for v in res.x]
    y = [max(rat(-v), Fraction(0)) for v in res.ineqlin.marginals]
    # primal feasibility: 1 + sum_i x_i omega_s(i) >= 0 for every nontrivial s
    assert all(1 + sum(xi * omega[s][i] for xi, i in zip(x, var)) >= 0 for s in nontriv), zero
    # dual feasibility: sum_s y_s (-omega_s(i)) >= 1 for every variable i
    assert all(sum(ys * -omega[s][i] for ys, s in zip(y, nontriv)) >= 1 for i in var), zero
    assert sum(x) == sum(y), (zero, sum(x), sum(y))
    return 1 + sum(x)

print("\nexact check (rational primal and dual solutions):")
three = [(6,1), (4,2,1), (7,)]
cases = [()] + [(r,) for r in three] + [tuple(c) for c in itertools.combinations(three, 2)] + [tuple(three)]
cases += [(parts[i],) for i in allowed if parts[i] not in three]
for z in cases:
    print("  bound with", z, "set to 0 =", lp_exact(z))

# A certificate for the bound 143: the inequalities of the eigenspaces of multiplicities
# 77, 637, 1365 (lambda = (6,1), (5,2), (5,1,1)) with the multipliers 649/27, 1040/27, 715/9.
cert = {77: Fraction(649, 27), 637: Fraction(1040, 27), 1365: Fraction(715, 9)}
rows = {mult[s]: s for s in nontriv if mult[s] in cert}
assert len(rows) == 3
coef = {parts[i]: sum(c * omega[rows[d]][i] for d, c in cert.items()) for i in allowed}
const = sum(cert.values())
print("certificate: constant", const, "coefficients", sorted(set(coef.values())))
assert const == 142 and all(v == -1 for v in coef.values())
print("so sum of a_mu <= 142 for every distribution on the 8 relations, and |L| <= 143")
