# Optimal binary packing and signed triangle routes

The invariant complex carrier in the [main note](README.md) is one preservation model. Ordinary binary tournaments have two more, with different optima.

## A single short decoder on 2n vertices

Use one fixed partition X⊔Y with n vertices per side. Put the binary input A on X→Y, fixing both internal tournaments, and subtract the fixed input-zero baseline. The resulting difference is

    D_A = [[0,A],[-Aᵀ,0]].

The single fixed input-identity difference satisfies

    -D_A D_I = diag(A,Aᵀ).

The first block transports every word on the same board size, independent of its degree. The second transports the reversed word transposed; it does not give the same reading after the order is forgotten. This is an arithmetic decoder using genuine tournament differences, not a claim that one raw ordinary tournament adjacency is invariant on the real first block.

On n≥3 original vertices a single comparison flip yields K_ij=E_ij−E_ji. For three distinct labels,

    K_ik K_kj=E_ij.

Then E_ij E_ji=E_ii. In this precise sense a three-vertex relay converts an antisymmetric comparison into an independently usable ordered direction. It holds in every characteristic. The result yields all matrix units from fixed ordinary tournament differences, but uses an independently marked comparison for each route.

## The size-optimal binary carrier when arbitrary fixed decoding is allowed

One labeled input-dependent tournament on N vertices has binom(N,2) free bits. To encode every n×n binary matrix injectively one needs binom(N,2)≥n². This lower bound is attainable **with exact algebraic decoding**, not just abstract counting. Assign each (i,j) a different oriented duad (u,v) in the carrier. Fix an n-coordinate output block and form

    Σ_(i,j) E_(i,u) T E_(v,j) = diag(A,0),

where the output block is placed first. Each term transports the assigned orientation bit to its prescribed matrix unit. The fixed E's can all be implemented by the signed triangle routes above when N≥3. For n=1 two vertices suffice directly by their two possible arc orientations and a fixed return. So the optimum is

    N_min(n) = ceil((1+sqrt(1+8n²))/2).

This buys a smaller carrier at the cost of a coordinatewise decoder. It is not the same preservation statement as the fixed invariant U on 2n+1 complex vertices.

## The old 6, 8, 12, 23, 50, 133 numbers separate into two Pell rails

**No spare comparisons:** equality binom(N,2)=n² says (2N−1)²−8n²=1. Multiplication by 3+√8 gives (n,N)=(1,2),(6,9),(35,50),(204,289),… . A 6×6 board fills all comparisons of a 9-vertex tournament. A 35×35 board fills all comparisons at Hoffman–Singleton's order 50, purely as a packing result. The next saturated order is 289=17².

**Exactly two spare comparisons:** binom(N,2)=n²+2 says (2N−1)²−8n²=17. The Pell orbit starting at 5+√8 gives (n,N)=(1,3),(8,12),(47,67),(274,388),… . Accordingly the half-frame addresses 2N−1 are **5→23→133**, generating the old Paley/Chan–Pak numbers from a norm-17 condition. At the 8×8 rung a 12-vertex tournament gives 66 comparisons, with **exactly two independent spare tags** after packing the 64 matrix values. Those tags can be used for orientation or memory, but are not forced to have a particular application.

This gives a clean interpretation of the two-triangle and single-tournament readings. The former keeps the original directional ports and diagnoses actual metagraph lines; the latter optimizes bit capacity after allowing fixed signed transports. Equal counts do not supply a map that preserves every symmetry automatically.
