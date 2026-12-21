# A two-variable inverse reads prime roots with synchronized p-cycles

Extend the [aggregate prime cycle-index inversion](https://github.com/eliottcassidy2000/math/blob/fc2c480b3afcd19e58da81f448cdd3e9c897023b/research/euler-a000568-invert-prime-cycle-index.md) and [Euler's two rotating cycles](https://github.com/eliottcassidy2000/math/blob/2d33bff4471c8c8f30a137c2af460ea57d83f6bf/research/euler-prime-tournament-two-rotating-cycles.md). For p odd prime, the exact number of labeled prime tournaments fixed by three synchronized p-cycles is

    t³(2^(3p) - 12*2^p +16) + 6p t²(2-2^p) +4p² t,   t=2^((p-1)/2).

It is 3096 for p=3, and 2059600 for p=5. All multiplicities k admit one two-variable formal inversion, without other permutation cycle lengths or tournament enumeration.

## Restrict the Dynkin state to two cycle sizes

Set x=p_1 and y=p_p, all other cycle-index variables zero. Write

    L(x)=sum_(a>=0) 2^binom(a,2) x^a/a!,
    H=L-1,
    w_b=2^[b(p-1)/2+p*binom(b,2)]/(p^b b!).

For a fixed permutation with a fixed vertices and b p-cycles, its free arrow bits are binom(a,2)+ab+b(p-1)/2+p binom(b,2). Therefore the restricted nonempty tournament cycle index is

    T_p(x,y)=sum_(b>=0) w_b y^b L(2^b x)-1.

Let R_p be the corresponding restriction of the prime quotient index. Gallai decomposition gives

    T_p/(1+T_p) = x + R_p(T_p(x,y), H(y)).

This follows because a fixed root vertex pulls in a T_p subtree, and a root p-cycle calls the p-th Adams copy of the tournament index; after restriction only the singleton-cycle variables can survive under that substitution, yielding H(y). A quotient cycle of any other size cannot produce a permutation with cycles only 1 and p. This is the same global decomposition as the full cycle-index inversion, now closed within two registers.

Set u=T_p(x,y) and v=H(y). These two power series are formally invertible jointly: the linear term T_p=x+w_1 y and H(y)=y. Let y=Y(v)=H^-1(v) and let x=X(u,v) solve T_p(X,Y(v))=u. Then

    R_p(u,v)=u/(1+u)-X(u,v).

In particular R_p(0,v)=-X(0,v): a pure synchronized-cycle prime-root index is literally the negative x-coordinate of the zero-locus T_p(x,Y(v))=0. The coefficient of v^k multiplied by p^k k! (the centralizer of k p-cycles) counts prime labeled orientations fixed by that permutation. This supplies an exact direct recurrence for every k, including one and two cycles, with no census of intermediate tournaments.

## Three synchronized cycles, explicitly

Put w_1=t/p, w_2=t² 2^p/(2p²), w_3=t³ 2^(3p)/(6p³). First solve T_p(X,y)=0 as an ordinary y-series, obtaining

    X=-w_1 y + (w_1²-w_2)y²
      +(-8/3 w_1³+4 w_1 w_2-w_3)y³+O(y^4).

The other inverse is Y=v-v²+(2/3)v³+O(v^4). Hence

    [v] R_p(0,v)=w_1;
    [v²] R_p(0,v)=w_2-w_1²-w_1;
    [v³] R_p(0,v)=w_3-4w_1w_2+8/3 w_1³-2w_2+2w_1²+2/3 w_1.

The second coefficient reproduces Euler's exact two-shore formula 2^(2p-1)-2^p-2p t after multiplying by 2p². Multiplying the third by 6p³ yields the claimed three-shore formula. No assumption that prime quotient representatives or their symmetry types are classified is required.

The same inverse gives all mixed a fixed / b rotating prime-root coefficients by retaining u, not merely pure cycles. This is a sharp example of the user's desired currying: the full unlabelled tournament index can be specialized to a selected symmetry clock, then inverted in that clock without losing the fixed-point data relevant to it. The restriction is exact specifically because the allowed lengths {1,p} are closed under taking divisors. This is not an empirical recurrence of the scalar total A000568.

## One fixed vertex and three synchronized shores

The new vertex in Euler's odd two-shore case is encoded by the derivative, not an extra unmarked factor. Since R_p(u,v)=u/(1+u)-X(u,v), its coefficient of u v^k for k>=1 is the negative coefficient of v^k in X_u(0,v)=1/T_{p,x}(X(0,v),Y(v)). Before substituting Y, the derivative expands as

    T_{p,x}=1+A y²+B y³+O(y^4),
    A=2(w_2-w_1²), B=16w_1³-24w_1w_2+6w_3.

Hence the uv² and uv³ coefficients of R_p are A and B-2A. Multiplication by the centralizer gives the two-shore count 2^p(2^p-2) (as in Euler's result) and the new three-shore count

    6t³(2^(3p)-12*2^p+16)+12p t²(2-2^p).

This is 19872 at p=3 and 12412800 at p=5. We independently checked the p=3 values 3096 (no fixed vertex) and 19872 (one fixed vertex) by exhaustive 4096 and 32768 invariant arrow assignments respectively, rejecting precisely those with a nontrivial proper module. The proof and the finite check use different representations. The derivative distinguishes the same three-shore root under a fixed new perspective; it does not treat the two boards as unrelated scalar counts.
