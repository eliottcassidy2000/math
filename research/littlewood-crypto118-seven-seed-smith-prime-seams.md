# Exact prime-support separation and cross-rung 13 seam for regular-seven Smith towers

Ordered session 159/223; pinned crypto-notes manifest directory 000118 (manifest only). Independent number theory of the two non-DRT seed blocks computed in 116–117.

At t=2^h define
a=8t-1, U(t)=16t²-16t+1 (polarized seed correction),
V(t)=64t³-80t²+24t-1 (cyclic seed correction).
The decisive polynomial identity is
V(t)=(4t-1)U(t)+4t.
Since U(t)≡1 modulo 4t, **gcd(U(t),V(t))=1 at every integer t**. Hence the two seed-specific extra Smith modulus families have disjoint prime support at every common rung. Any prime occurring in both actual torsion groups must belong to the shared order a (except trivial absence of that factor in some first-rung groups). No generic random-prime heuristic is involved.

Furthermore gcd(a,U) divides3 by U=a²-3(4t)², and gcd(a,V) divides7 by reducing at 8t=1 (8V≡7 mod a). At dyadic t:
- 3|U iff h odd, with v_3(U)=1 (t≡-1 mod3, U(-1)=33, U'(-1) divisible3).
- 7|V iff 3|h, with v_7(V)=1 as in 117.
- For odd p>3 dividing U, (3/p)=1 from a²≡3(4t)²; hence p≡1 or11 mod12.
- For odd p≠7 dividing V, the real seventh-root field splits, hence p≡±1 mod7. If h is odd it also requires (2/p)=1, since 2^h*4(y+1)²=1 in F_p (117).

## Neighboring rung seam
Reduce V(2t) modulo U(t). Using t²=t-1/16 and t³=15t/16-1/16 gives
V(2t)≡13(16t-1) mod U(t).
Because gcd(U(t),16t-1)=1 (reduce 16U at 16t=1), the gcd(U(t),V(2t)) divides13 exactly. Mod13, U has roots t=8,6, which are 2³ and 2⁵; ord_13(2)=12. Thus
gcd(U(2^h),V(2^(h+1))) = 13 if h≡3 or5 mod12, and 1 otherwise.
In the reverse neighboring direction, 4V(t/2)≡-(2t+1) mod U(t), so gcd divides13 again; for h>=2 it equals13 iff t=6 mod13, i.e. h≡5 mod12. These are marked asymmetric cross-rung coincidences, despite perfect same-rung separation.

## All shifts, finite exact fence
For multiplier s=2^r, r>=0, the remainder of V(st) modulo U(t) is A_s t+B_s with
A_s=60s³-80s²+24s,
B_s=-4s³+5s²-1.
Any common divisor divides A_s²+16A_sB_s+16B_s², by multiplying out the quadratic relation. Removing gcd(A_s,B_s) gives a sharper primitive linear fence where needed. This is an exact finite list of possible common primes for each fixed shift, not a distribution claim.

Three historical roots: the earlier 193/31 mandatory-prime Gilbreath mark, twin-prime sandwich and 13/19 seam work, and prior local height determinant CRT obstruction. The arithmetic here is structurally forced by two specific seven-vertex topologies, while numerological echoes remain separate from any open-prime conjecture.
