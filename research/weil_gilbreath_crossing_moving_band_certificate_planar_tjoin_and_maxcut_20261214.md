# Crossing moving-band parity receipts: planar matching and unrestricted hardness

**Scope:** exact minimization of moving-band driver support from supplied parity receipts on a Boolean Newton tape. This neither proves that every prime tail has enough drivers nor prices the exact prime bits needed to generate a receipt.

[Gauss's moving-band face projections](https://github.com/eliottcassidy2000/math/blob/89b91bf90ab39d901d3d8c9d3295e8e7d22cb1db/research/gilbreath_moving_driver_bands_face_projection_and_sharp_budget_20261214.md) give a sharp support budget for nested or disjoint bands, by XORing child readings out of the parent. Arbitrary overlaps no longer partition that way. Nevertheless **two noncrossing layers** admit an exact polynomial algorithm even when there are many crossings between layers. Arbitrary overlaps give an NP-complete decision problem even with unit costs in one lane and internally consistent data.

## Exact quotient by prefix parity

Work in one low-order lane. Number its retained driver slots 0,…,m−1 and let x_i be the Boolean paid marks. A measured band [a,b) gives the XOR y_ab of x_a,…,x_(b−1). Put P_0=0 and P_j=Σ_(i<j)x_i modulo 2. The measurements are the signed chords P_a XOR P_b=y_ab on vertices 0,…,m. In each connected chord component, choose a reference solution α_i; this is possible iff the measured labels sum to zero on every chord cycle. One signed component search either finds α or rejects inconsistent data.

All solutions are P_i=α_i XOR z_(C_i), where z_C is one free bit per chord component. The normalizing P_0=0 only fixes the simultaneous global complement, leaving costs unchanged. A physical step i is now a quotient edge e=(C_i,C_(i+1)) with preferred difference τ_e=α_i XOR α_(i+1). Its cost w_i≥0 is paid exactly if z_(C_i) XOR z_(C_(i+1)) differs from τ_e. Keep loops and parallel edges; a loop's cost is fixed. Different low lanes may be minimized separately if the only supplied information is the set of band-parity vectors. Any constraint between lanes is extra data, outside this assertion.

The quotient is exactly a signed, field-free Ising ground-state problem. Choosing the support certificate is not analogous to choosing independent cheapest slots in residual zones once bands cross.

## Two noncrossing chord layers: match the frustrated faces

Call a family noncrossing if endpoints do not strictly interleave (a<c<b<d or the reverse). Common endpoints and containment are permitted. If the chords split into two such families, draw one over the prefix line and the other below it, and include all physical steps of the line. The drawing is planar. Contract each consistent chord component along a spanning tree and delete the other chord edges. The physical step quotient remains a plane multigraph.

Let D be the set of physical edges where the chosen solution violates τ. For any face f, the xor of differences of z along its boundary vanishes (count boundary edges with multiplicity). Hence f has odd D-degree in the dual **iff** the sum of τ around that face is odd. Conversely, if a candidate D satisfies those face parities, τ XOR 1_D has sum zero on every cycle because the plane face boundaries span the binary cycle space. Integrating this difference function on the connected quotient gives a valid z. In particular loops and bridges obey the same dual rule.

The exact minimum over D is therefore a minimum-weight T-join in the planar dual, with T the odd faces. It can be computed by shortest-path distances on T followed by minimum perfect matching. This is the classical [Ising-to-postman correspondence](https://iopscience.iop.org/article/10.1088/0305-4470/15/10/028), with [Edmonds–Johnson](https://research.ibm.com/publications/matching-euler-tours-and-the-chinese-postman) supplying the T-join algorithm. Recover original support by integrating the returned differences to the prefix vertices. The sufficient two-layer condition can be checked by bipartiteness of the graph of strict chord crossings. Planarity of the signed quotient suffices even when the original chords are not two-layer drawable.

## Unrestricted overlaps: a polynomial reduction from Max-Cut

Given a connected graph G, double every edge and take an Euler tour, giving vertex names v_0,…,v_m=v_0 in order along a new prefix line. At every occurrence i use offset α_i=i mod 2. Tie all occurrences of the same name by measurements of the form P_i XOR P_j=α_i XOR α_j, using just a chain through the occurrences of that name. These are legitimate contiguous intervals on the line. There is no measurement-cycle inconsistency: P_i=α_i already satisfies them, and in fact the chord graph is a forest of paths.

For each physical step along the Euler tour, τ=1. Thus the weight of any compatible support is exactly twice the number of edges of G *not* in the cut defined by z. Every cut gives a compatible support. Minimum weight is 2(|E(G)|−MaxCut(G)); testing a given upper cost is in NP and is NP-hard. The maximum-cut restriction to connected graphs loses no hardness: disconnected components can be joined by bridges whose cuts can all be realized by independently flipping component colors. The reduction uses unit physical costs and a single lane, and never assumes hostile or random prime inputs. It identifies the complexity of inference from an unrestricted interval-receipt interface, not the difficulty of prime distribution.

## Exact prime-label fixture

Use the first 4,096 odd primes, ending at 38,891. Keep the last 512 Newton orders and group them into eight consecutive blocks of 64 named lanes. Use these two noncrossing interval families on the eight blocks, all endpoints half-open:

    A = [0,8), [0,4), [0,2), [6,8)
    B = [1,7), [1,4), [5,7).

Family A alone certifies 132 paid drivers; B alone certifies 88. Together the overlapping receipts certify **224**, optimally, while there are actually 250 ones. The parity rank is seven per lane, so the joined receipts do not reconstruct every driver. Here the measured bands are retained as XOR receipts; the demonstration computes them from all original labels, so it is **not** claiming a 448-label prime sensor or some other input-bit saving. The point is the optimum conditional on those seven receipt vectors, not the information also present in discarded label coordinates.

This finite replay computes the true coefficients by the binary zeta transform, then compares all 256 candidate supports per lane against each receipt family. The general proofs do not rely on this enumeration.
~~~js
const N=4095,M=64,P=[],composite=new Uint8Array(100000);
for(let q=3;P.length<=N;q+=2)if(!composite[q]){
 P.push(q);for(let j=q*q;j<composite.length;j+=2*q)composite[j]=1;
}
const c=Uint8Array.from({length:N+1},(_,i)=>(P[N-i]>>1)&1);
for(let b=1;b<c.length;b*=2)for(let i=0;i<c.length;i++)if(i&b)c[i]^=c[i^b];
const A=[[0,8],[0,4],[0,2],[6,8]], B=[[1,7],[1,4],[5,7]];
function pc(x){let z=0;for(;x;x&=x-1)z++;return z;}
function receipts(x,rows){return rows.reduce((u,[a,b],i)=>u|((pc(x&((1<<b)-(1<<a)))&1)<<i),0);}
const lanes=Array.from({length:M},(_,v)=>{
 let x=0;for(let j=0;j<8;j++)x|=c[(56+j)*M+v]<<j;return x;
});
function certify(rows){
 const d=new Map();
 for(let x=0;x<256;x++){const r=receipts(x,rows);d.set(r,Math.min(d.get(r)??Infinity,pc(x)));}
 return [lanes.reduce((t,x)=>t+d.get(receipts(x,rows)),0),Math.log2(d.size)];
}
const got=[P.at(-1),certify(A)[0],certify(B)[0],...certify([...A,...B]),lanes.reduce((s,x)=>s+pc(x),0)];
if(got.join()!=="38891,132,88,224,7,250")throw Error(got);
~~~

## Reuse and arithmetic boundary

The [paired Pascal guard](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fault-tolerant-parity-guards-paired-pascal-fold.md) suggests retaining the two physical ends of a chord. The [Erdős #25 face-local test](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos25-face-local-joint-residue-spectral-budget.md) suggests using the actual shared face rather than merging incompatible marginal optima. The [mod-32 signed-wall cut](https://github.com/eliottcassidy2000/math/blob/44f8e8cde2e108e2ec5491eb46aff9585416a41a/research/gilbreath_mod32_joint_pair_cubic_certificate_one_cut_20261214.md) suggests reducing a physical sign-certification task to an exact graph optimization, but the graph and proof are different here: the present certificate is a *dual T-join*, not a directed cut.

A next arithmetic step would be to prove that prime-label panels on two noncrossing layers actually generate enough odd faces and adequate matching cost near the moving end. The algorithm makes that quantity exact when the receipts are given. It supplies no all-depth lower gap budget or proof of Gilbreath.
