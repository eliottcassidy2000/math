# Rank four: thirteen binary directions lift, fourteen do not

This finishes the next case of [the small-kernel mask lift](marked_registers_small_kernel_kneser_quotient_cost_20261210.md). It is stronger than demonstrating that a particular unsigned lift acquires a determinant of 3.

**Theorem (finite-exact).** Let B be any rank-four binary matrix. There is an integral matrix reducing to B mod 2 and keeping **every named binary independent subset** independent modulo every prime if and only if B has at most thirteen distinct nonzero columns. With fourteen distinct directions, there is not even an F₃ matrix (regardless of any choice of signs or integer lift) in which all the named binary bases survive.

This is about preserving the full list of individually good masks, including selected larger erasure patterns in the dual description. It is not an obstruction to a common register achieving only the optimum uniform mask size. Independent sets over F₂ may increase at other primes.

## Reduction to two finite fixtures

A binary independent set extends to a binary column basis, so it is enough to keep the bases. The group GL₄(F₂) acts transitively on unordered pairs of distinct nonzero directions since any two distinct nonzero binary directions are independent; it also acts transitively on single directions. For the upper bound, embed the set of distinct directions in a 13-element subset and transport its two missing directions to binary labels 14 and 15. Lift the inverse binary change of basis by elementary integral row operations (all binary row additions and swaps lift unimodularly). Duplicate columns can copy the chosen lift and zero columns can stay zero. The lower bound reduces to all directions except binary label 15; a 15-element putative lift would restrict to this 14-element fixture. Labels are bit masks, low bit first.

## Modulo 3, the fourteen-direction fixture cannot retain all its bases

Normalize the four columns labeled 1,2,4,8 to coordinate vectors using an invertible row change. Normalize each remaining projective representative so its first nonzero entry is 1. If a direction has 1 in coordinate j over F₂, its F₃ representative must also be nonzero in that coordinate, because replacing j's basis vector gives a binary basis. **Where the bit is 0 the F₃ coordinate is unrestricted**; this is what makes the negative statement rule out arbitrary integral lifts, not just signings. A residual diagonal row scaling by ±1 (with opposite projective rescaling of the four basis columns) makes the first additional column have every nonzero entry 1. Neither type of normalization changes whether any named basis survives.

Assign projective representatives in the order 1,2,4,8,7,11,13,14,3,5,6,9,10,12. At each step test exactly the binary bases completed at that step; discard the branch if a determinant is zero mod 3. The live prefix counts, including the empty prefix and the attempted full board, are
`1,1,1,1,1,2,7,13,13,28,36,48,24,8,0`.
There are 616 named binary bases in this fixture. No random search, numerical tolerance, or assumption on even entries is used.

## The thirteen-direction witness

In the order 1,2,4,8,3,5,6,9,10,12,7,11,13 take the four coordinate vectors followed by
`1100, 1010, 01−10, 1001, 010−1, 001−1, 1110, 1101, 1011`,
where each string lists signed entries (e.g. 01−10 is (0,1,−1,0)). The 440 determinants on named binary bases all have absolute value one. The following replay checks both the explicit witness and the complete ternary obstruction in ordinary integer arithmetic. In systematic kernel form G=[I|A], the associated marked parity check is [−A^T|I]; the kernel and erasure interpretation is the same as for rank three.

```js
const seq=n=>Array.from({length:n},(_,i)=>i), I=seq(4);
const bits=x=>I.map(i=>x>>i&1), eye=I.map(i=>bits(1<<i));
function permutations(a){return a.length?a.flatMap(x=>permutations(a.filter(y=>y!==x)).map(b=>[x,...b])):[[]];}
const perm=permutations(I).map(p=>[p,(-1)**p.reduce((s,x,i)=>s+p.slice(i+1).filter(y=>x>y).length,0)]);
const det=v=>perm.reduce((s,[p,e])=>s+e*p.reduce((a,j,i)=>a*v[i][j],1),0);
const table=X=>X.map((x,i)=>{
  const T=[];for(let a=0;a<i;a++)for(let b=a+1;b<i;b++)for(let c=b+1;c<i;c++){
    const U=new Set([0]);for(const y of [X[a],X[b],X[c],x])for(const z of [...U])U.add(y^z);
    if(U.size===16)T.push([a,b,c]);
  }return T.reverse();
});
const X=[1,2,4,8,7,11,13,14,3,5,6,9,10,12], T=table(X);
const P=seq(81).map(n=>I.map(i=>Math.floor(n/3**i)%3)).filter(v=>v.find(x=>x)!==undefined&&v.find(x=>x)===1);
const choices=X.map((x,i)=>i<4?[eye[i]]:P.filter(v=>v.every((z,j)=>!bits(x)[j]||z)).filter(v=>i!==4||!v.includes(2)));
let V=[], nodes=Array(X.length+1).fill(0);
function search(i){
  nodes[i]++;
  if(i===X.length)return true;
  for(const v of choices[i]){
    if(T[i].some(([a,b,c])=>det([V[a],V[b],V[c],v])%3===0))continue;
    V[i]=v;if(search(i+1))return true;
  }
  return false;
}
if(search(0))throw Error("ternary lift exists");
const Y=[1,2,4,8,3,5,6,9,10,12,7,11,13];
const W=[...eye,[1,1,0,0],[1,0,1,0],[0,1,-1,0],[1,0,0,1],[0,1,0,-1],[0,0,1,-1],[1,1,1,0],[1,1,0,1],[1,0,1,1]];
if(W.some((v,i)=>v.some((z,j)=>((z&1)!==bits(Y[i])[j]))))throw Error("wrong parity");
let tested=0;
table(Y).forEach((L,i)=>L.forEach(([a,b,c])=>{
  if(Math.abs(det([W[a],W[b],W[c],W[i]]))!==1)throw Error("bad witness");
  tested++;
}));
console.log({nodes,tested,candidateBases:T.flat().length});
```
