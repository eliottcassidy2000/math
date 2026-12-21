# A passing rank-six tensor cannot have a fully symmetric chart

After the [linear autotopism theorem](./hadamard-rank-six-probes-no-fixed-free-jordan-involution.md), symmetries permuting the three tensor legs are a separate question.

Identify all spaces with V and write the symmetric trilinear form T(v,x,y). The map D:V→V* with D(x)(v)=T(v,x,x) is linear over F₂ by the symmetry of the last two legs. If a nonzero v annihilated its image, the bilinear slice T(v,-,-) would be alternating and hence have even rank, contrary to rank five. Thus D is injective. But the kernel partner r is an involution because symmetry of the first two legs gives T(r(v),v,-)=0. On the odd set of 63 nonzero points it has a fixed point x. Then T(x,x,-)=0 and full symmetry gives D(x)=0, contradiction.

This excludes any full permutation symmetry that acts trivially on its fixed leg for each transposition. Under that additional assumption, one chooses charts by transporting a basis from one leg to the others through the S₃ action; the chart is independent of the transport because the original leg stabilizer acts trivially. The argument works in any even dimension with odd corank-one rank. It does not exclude tensor symmetries that involve a nontrivial map on their fixed leg, nor asymmetric witnesses.
