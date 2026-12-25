# m1certificate.sage -- ancillary file of the paper "Quartic power series over F_5 and a conjecture of Lasjaunias and Yao"
# (G.-N. Han).  Standalone SageMath script.
#
#   sage m1certificate.sage            checks the certificate (C0)-(C2) of Section 4 for the sixteen polynomials B = B_k(cx)   (about 20 s)
#   sage m1certificate.sage appendix   prints the two tables of Appendix A (B = B_1(2x)) and re-checks (C0)-(C2) from the tables alone
#
# Notation of the paper: K = F_5, alpha = alpha_B = T/Gbar(1/T) = [a_1, a_2, ...], Gbar = prod_j B(x^(5^j)), and alpha = M_0(alpha^5) with
# M_0 = (T^(d-4), 0; 0, B*), B*(T) = T^d B(1/T), d = deg B (Lemma 4.1(d)); the variable T is called z below.
# A STATE is a matrix M = (U, V; W, Y) over K[z] up to a scalar factor; here it is the tuple (U, V, W, Y), normalized by norm().
#   Reading the letter a = lam z + mu (stored as the pair (lam, mu)) replaces M by M (a^5, 1; 1, 0), with a^5 = lam z^5 + mu.
#   M can write if W != 0, deg Y != deg W + 5 and deg(UY - VW) < deg W + max(deg W + 5, deg Y) (condition (4.1));
#   it then writes b = U div W and becomes (W, Y; U - bW, V - bY).   delta(M, a), omega(M, a): state and word after reading a and
#   writing as long as possible (function step).
# CERTIFICATE (Section 4.3): a finite set P of pairs (state, letter) and a map phi on states (read off a run, phi(s_i) = s_(5i-4)) with
#   (C0) (M_0, a_1) in P, phi(M_0) = M_0, and deg a_1 = deg a_2 = 1 (a_1 = z - g_1 and g_2 != g_1^2);
#   (C1) for (M, a) in P, omega(M, a) has exactly five letters;
#   (C2) for (M, a) in P, with t_0 = phi(M) and t_(m+1) = delta(t_m, w_m): every (t_m, w_m) is in P and t_5 = phi(delta(M, a)).
# Proposition 4.4 then gives: every partial quotient of alpha_B has degree one.
import sys
F = GF(5); R.<z> = F[]

B1 = (1 + z)*(1 + z + z^2)^2                 # 1 + 3z + 3z^4 + z^5
B2 = R([1, 2, 2, 1, 3, 1])                   # (z + 4)(z^2 + 2z + 3)^2
B3 = (1 + z)^2*B1                            # (1 + z)^3 (1 + z + z^2)^2
B4 = (1 - z)^2*B2

def classes():
    """The 16 polynomials B_k(c z), c in F_5^*: distinct, B(0) = 1, and not squares (a factor with odd exponent)."""
    cl = sorted(set(tuple(B(c*z).list()) for B in (B1, B2, B3, B4) for c in F if c != 0))
    assert len(cl) == 16
    for c in cl:
        f = R(list(c)); assert f(0) == 1 and any(e % 2 for _, e in f.factor())
    return [list(c) for c in cl]

def norm(M):
    g = gcd([e for e in M if e != 0]); M = [e // g for e in M]
    lc = [e for e in (M[2], M[3], M[0], M[1]) if e != 0][0].leading_coefficient()
    return tuple(e / lc for e in M)

def emit(M):
    A, B, C, D = M; out = []
    while C != 0 and not (D != 0 and D.degree() == C.degree() + 5):
        dden = max(C.degree() + 5, D.degree() if D != 0 else -1)
        if (A*D - B*C).degree() - C.degree() - dden >= 0:
            break
        a = A // C; out.append(a); A, B, C, D = C, D, A - a*C, B - a*D
    return norm((A, B, C, D)), out

def step(M, let):
    """(delta, omega) for a letter (lam, mu); omega as a list of polynomials."""
    lam, mu = let; b = lam*z^5 + mu; A, B, C, D = M
    return emit((A*b + B, A, C*b + D, C))

def letter(a):
    return (a[1], a[0]) if a.degree() == 1 else None

def M0(cls):
    rho = R(cls); d = rho.degree(); rs = R(list(reversed(rho.list())))
    return norm((z^(d - 4), R(0), R(0), rs))

def first_letter(cls, N=40):
    """a_1 = polynomial part of alpha = 1/uhat, from the power series Gbar."""
    P.<t> = PowerSeriesRing(F, default_prec=N)
    G = P(1).add_bigoh(N); k = 1
    while k < N:
        G *= P(cls)(t^k).add_bigoh(N); k *= 5
    L.<w> = LaurentSeriesRing(F, default_prec=N)
    al = 1/(w*L(G.list()) + O(w^N))
    return letter(R([al[0], al[-1]]))

def phi_table(cls, nin=4000):
    """Run the transducer on its own output; phi(s_i) = s_{5i-4} read off the run (checked to be a function)."""
    a1 = first_letter(cls); seq = []; st = []; M = M0(cls); i = 0
    while len(st) < 5*nin:
        inp = a1 if i == 0 else seq[i]
        st.append(M); M, out = step(M, inp); i += 1
        assert len(out) == 5 and all(letter(a) for a in out)
        seq += [letter(a) for a in out]
    assert seq[0] == a1
    phi = {}
    for i in range(nin):
        assert phi.setdefault(st[i], st[5*i]) == st[5*i]
    return a1, phi

def certify(cls):
    a1, phi = phi_table(cls)
    c1, c2 = F(cls[1]), F(cls[2])
    assert a1 == (1, -c1) and c2 - c1^2 != 0                     # base: deg a_1 = deg a_2 = 1
    s0 = M0(cls)
    assert phi[s0] == s0                                          # (0)
    P = {(s0, a1)}; todo = [(s0, a1)]
    while todo:
        s, a = todo.pop()
        ds, w = step(s, a)
        assert len(w) == 5 and all(letter(x) for x in w), ('(1) fails', s, a, w)
        assert s in phi and ds in phi, ('phi undefined', s, ds)
        t = phi[s]
        for x in w:
            pr = (t, letter(x))
            if pr not in P:
                P.add(pr); todo.append(pr)
            t, _ = step(t, letter(x))
        assert t == phi[ds], ('(2) fails', s, a)
    return len(P), len(set(s for s, _ in P))


def run_certificate():
    total = 0
    for c in classes():
        rho = R(c)
        nP, nS = certify(c)
        total += 1
        print('B =', c, '=', rho.factor(), ':', nP, 'pairs,', nS, 'states: certificate OK', flush=True)
    print(total, 'polynomials certified')

def run_appendix():
    """Appendix A: B = B_1(2x) = 1 + x + 3x^4 + 2x^5."""
    cls = [1, 1, 0, 0, 3, 2]
    a1, phi = phi_table(cls, 400)
    s0 = M0(cls); P = {(s0, a1)}; todo = [(s0, a1)]; order = []
    while todo:
        s, a = todo.pop(0); order.append((s, a)); ds, w = step(s, a); t = phi[s]
        for x in w:
            pr = (t, letter(x))
            if pr not in P: P.add(pr); todo.append(pr)
            t, _ = step(t, letter(x))
    states = []
    for s, a in order:
        if s not in states: states.append(s)
    for s, a in order:
        ds, _ = step(s, a); assert ds in states and phi[s] in states
    S = lambda s: 'S_{%d}' % states.index(s)
    def pol(f):
        f = R(f)
        if f == 0: return '0'
        terms = []
        for k in reversed(range(f.degree() + 1)):
            c = int(f[k])
            if c == 0: continue
            mon = '' if k == 0 else ('T' if k == 1 else 'T^{%d}' % k)
            terms.append((str(c) if (c != 1 or k == 0) else '') + mon)
        return '+'.join(terms)
    L = lambda l: pol(l[0]*z + l[1])
    print('% Table 2: the states S_i = (U, V; W, Y) and phi(S_i)')
    if True:
        for k, s in enumerate(states):
            sys.stdout.write('$S_{%d}$ & $%s$ & $%s$ & $%s$ & $%s$ & $%s$\\\\\n' % (k, pol(s[0]), pol(s[1]), pol(s[2]), pol(s[3]), S(phi[s])))
    print('% Table 3: the pairs (S, a) of P, the word omega(S, a) and the state delta(S, a)')
    if True:
        for k, (s, a) in enumerate(order):
            ds, w = step(s, a)
            sys.stdout.write('%d & $(%s,\\,%s)$ & $%s$ & $%s$\\\\\n' % (k + 1, S(s), L(a), ',\\ '.join(pol(x) for x in w), S(ds)))
    # re-check (C0)-(C2) using only the tables: delta and omega on the pairs of P, and phi on the states
    D = {(s, a): step(s, a) for s, a in order}
    assert (s0, a1) in D and phi[s0] == s0
    for (s, a), (ds, w) in D.items():
        assert len(w) == 5 and all(letter(x) for x in w)
        t = phi[s]
        for x in w:
            assert (t, letter(x)) in D
            t = D[(t, letter(x))][0]
        assert t == phi[ds]
    print('%', len(states), 'states,', len(order), 'pairs; (C0)-(C2) re-checked from the tables alone')
    print('% a_1 =', L(a1), '  B* =', R(list(reversed(cls))))


if 'appendix' in sys.argv[1:]:
    run_appendix()
else:
    run_certificate()
