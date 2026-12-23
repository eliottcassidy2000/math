# All three-versus-two Newton collisions are the basic 36 braid

Ordered session 132/223; manifest 000091-monotone-attacks-early-warning, pinned crypto-notes a9d52cd52f439085d5bcb306a8c318cd258878e9 (manifest only, no attack research). Independent arithmetic of polynomial compositions; advances the Newton rewrite-generation conjecture of 089 with an unrestricted short-word theorem.

Consider two inner-to-outer words A=(a,b,c), B=(d,e), all integers >=2, same product M=abc=de. For every prime p their derivative-excess registers are
D_p(A)=alpha+a beta+ab gamma,
D_p(B)=delta+d epsilon,
where each Greek letter indicates divisibility of its corresponding layer by p. Thus every nonzero D_p(B) is 1,d,d+1.

**Theorem.** Equality of total product and every prime derivative-excess register holds exactly for
(a,b,c)=(2,2,3^t), (d,e)=(3,4*3^(t-1)), t>=2.
Among those words, equality of the FULL generic Newton envelopes holds only at t=2, the basic 36 braid.

## Proof of derivative classification
Case I: some p divides b but not c. Its excess is a or a+1, hence d<=a+1. For any prime of c its excess is >=ab and therefore ab<=d+1<=a+2. Since a,b>=2, necessarily a=b=2. The chosen beta-only prime is 2, so c is odd. The excess at2 is 3, and at any prime of c it is 4. The only common possible d is 3; then every prime of c must divide both d and e, so c=3^t, t>=2, and e=4*3^(t-1). Direct substitution verifies the equality.

Case II: every prime of b divides c. If c contains an additional prime outside b, compare excesses at a prime inside b and one outside b, both dividing c. Their difference is >=a-1. Both values lie in {d,d+1}, so a=2 is necessary and the difference must be 1: the inside prime has alpha=0 and the outside prime alpha=1. Thus b is odd, the outside prime is 2, and every prime of b has excess 2b+2, whereas 2 has excess 2b+1. This forces d=2b+1 and every prime of b must divide d. Impossible because gcd(b,2b+1)=1.

It remains rad(b)=rad(c). At these primes the excess is a(b+1)+alpha. Hence d is a(b+1)-1, a(b+1), or a(b+1)+1.
- At d=a(b+1)-1 every prime of c has alpha=0. Then every prime of a has excess1 and must divide d, contrary to gcd(a,d)=1.
- At d=a(b+1)+1 every prime of c has alpha=1, so all primes of M divide a. But gcd(a,d)=1, contrary to d|M.
- At d=a(b+1), e=bc/(b+1) is not integral because rad(b)=rad(c) and gcd(b+1,bc)=1.
Case II is impossible.

## Full-envelope classification
At characteristic2 all surviving derivative pairs have identical lower envelopes. At characteristic3, A has a single corner: scaled G_A=min(3^t b,b+4), using b here as the relative-excess variable rather than the middle layer. B has first corner at b=1/2 (its initial pure 3 layer); the second hinge hits that same corner precisely when 3/(3^(t-1)-1)=3/2, i.e. t=2. When t>2 it inserts a distinct corner, which cannot disappear under composition. Thus only t=2 survives. The t=2 equivalence was already proved directly in 085.

This proves a genuine all-size slice of the rewrite-generation conjecture, not another finite cutoff. Three roots: earlier 27/127 prime-power registers (the 3^t family is exactly the derivative ambiguity), Collatz mixed dyadic/ternary first-hit comparison, and Ferrers seam-splitting vs equality. The canonical local braid is forced by prime SUPPORT even before the lower envelope rejects all taller variants.
