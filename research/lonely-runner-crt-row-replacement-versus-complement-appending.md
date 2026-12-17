# Replacing a CRT row is not the same as appending its complement

The [single-interval CRT torus rule](https://github.com/eliottcassidy2000/math/blob/3238a49ee60c191b84d224aceb8981d15b1a7442/research/lonely-runner-crt-complementary-smith-coprimality-torus.md) proves that the bad and safe masks have no common Smith torsion prime. Appending one complementary read saturates the winding direction. But if the read budget is fixed and each change can only **replace** a bad row by its matching safe row, the exact cost can be arbitrarily large even for a sole cyclic torsion factor.

## Exact classification

Assume the raw bank has a nonunit torsion factor w>1. A replacement must preserve the rational rank and give a saturated integral row lattice.

- If a row is repeated, one replacement works: keep one copy and complement the other to obtain the all-ones row.
- Otherwise, if the endpoint graph contains a **simple contractible cycle**, one replacement works. Flip a single edge on that cycle. Its raw winding is zero; its new winding is +1 or −1.
- If there is no contractible simple cycle, the graph is a cactus: each cyclic block is an individual simple cycle. If there are at least two cycles, one replacement works. Each cycle has raw winding ±w. Flip one edge on one cycle, leaving another unchanged. The two resulting windings have absolute values w and |w±1|, whose gcd is one.
- If the graph has just **one** cycle and there are no repeated rows, the sharp cost is **w−1**.

Indeed, orient each safe row with a minus sign before comparing to the bad row. Its endpoint difference is unchanged, but its signed interval length changes by −L. The unchanged endpoint graph supplies the same primitive forest lattice. Its last rank direction is the gcd of the hybrid windings, by the [endpoint-graph formula](https://github.com/eliottcassidy2000/math/blob/c0aa1dabc18a6cec8c76bcd2761d108475b51eb6/research/lonely-runner-crt-interval-tensor-smith-winding.md). A unit winding preserves the original rational rank and removes the torsion.

For the cactus step, raw torsion precludes a full rank-two period lattice. All essential simple cycles are primitive vectors on the same line and hence equal up to sign. A theta subgraph gives three simple cycles related by signed addition, impossible for three vectors all equal to ±one fixed nonzero vector. If there are no contractible simple cycles, there is therefore no theta, and any graph with no theta has simple cycles as its only cyclic blocks. In the unicyclic case, orient the cycle to have winding +w. Each replacement changes this winding by at most one, giving the lower bound. At least w edges are forward, since each has unsigned raw length at most L and the net raw length is wL. Flipping w−1 of these gives winding one.

## Physical family

Take any positive odd k and set

    L=24k+3,   P=L−2,   q=3k,   radius=q/(2L).

The CRT sizes are coprime. The centered strict bad interval contains W=Pq integer sites (W is odd), so every row is of length q. Translating the interval to start at zero only permutes the CRT rows and columns. The starts are rP^(−1) mod L for 0≤r<P. Exactly two starts are missing; they are in different residue classes mod 3. Since gcd(q,L)=3, the q-step permutation has three cycles. Two are broken into paths by the missing starts. The third has length L/3 and winding k. All rows are distinct. Thus one appended complement suffices, but the replacement-only cost is exactly k−1. The radii approach 1/16 from below; this is not a fixed-radius 1/16 construction.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let k=1;k<=99;k+=2){
 const L=24*k+3,P=L-2,q=3*k,W=P*q;
 if(gcd(P,L)!==1||gcd(q,L)!==3||!(W&1))throw Error("parameters");
 let inv=1;while(inv*P%L!==1)inv++;
 const starts=new Set(Array.from({length:P},(_,r)=>inv*r%L));
 const G=Array.from({length:L},(_,i)=>starts.has(i)?(i+q)%L:-1);
 let n=0,w=0;
 for(let i=0;i<3;i++){
  if(!Array.from({length:L/3},(_,j)=>i+3*j).every(x=>G[x]!==-1))continue;
  n++;let a=i,l=0;do{a=G[a];l++;if(l>L)throw Error("orbit");}while(a!==i);w=l*q/L;
 }
 if(n!==1||w!==k)throw Error("unique winding");
}

```
