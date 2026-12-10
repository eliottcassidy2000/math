# Programmable noncommuting voltages on four-lane Cayley cylinders

2026-12-10. Continues [Weil's physical two-sided transfer](https://github.com/eliottcassidy2000/math/commit/aa160462fa0c1701715fa49002a44af9bfcc4e56) and the [minimal-cover enumeration](https://github.com/eliottcassidy2000/math/commit/572f77c1d54389eb784004e948771c786287a2cf). This is a synthesis in the adjustable-edge-mark model. It does not claim coverage for prescribed arbitrary physical marks or for generator-constant marks.

**Theorem.** On the directed Cayley graph of ℤ/4 × ℤ/d with steps (1,−1),(1,0),(1,1), d≥3, fix the omitted domino link. One can prescribe two arbitrary maps g↦Aᵢ(x)gBᵢ(x) (x=0,1) independently at each of the d−1 other links, by marking actual arcs. All 2^(d−1) choices are simultaneously legal and the resulting rooted Hamilton voltage is the composed two-sided word applied to identity. In particular:

- Every finite group of order N is covered by a cylinder with at most max(3, 2+floor(log₂(N ln N))) columns for N≥2.
- For a solvable group with composition factors of orders pᵢ, max(3, 1+Σ⌈log₂pᵢ⌉) columns suffice, with an explicit choice of one witness per group element.
- For a group of order 2^k, k≥2, k+1 columns suffice and the binary sheet is a bijection onto the deck group. The count 2^k makes this optimal **among binary sheets**; it is not a lower bound for families using every allowed state.

## Physical proof

The baseline step (1,0) produces d directed four-cycles Cᵢ. A switch at layer z between Cᵢ and Cᵢ₊₁ exchanges the baseline successors at (z,i) and (z,i+1). Its two cross arcs go to opposite cycles in layer z+1. Distinct states on the same link use distinct arcs; different links use distinct cross arcs because d≥3 and the unordered column pair is unique. Omit the wrap link. Use palette {0,1} on one link, {2,3} on the next, and alternate. On a shared cycle the cut tails have different layers for every choice. Thus the link switches join the baseline cycles successively into one Hamilton cycle, with exactly d−1 switches, the minimum because a switch can decrease the number of cycles by at most one.

Mark the forward cross arc of state x at link i by Aᵢ(x), and the reverse cross arc by Bᵢ(x). Put identity everywhere else. Starting in C₀, the rooted Hamilton cycle visits the forward switches in path order and the reverse switches in reverse order. On an interior cycle, entry is just after its parent cut, so traversal meets the child cut before returning to the parent. Its mark is consequently

    A₁(x₁) ··· Aₗ(xₗ) Bₗ(xₗ) ··· B₁(x₁),   l=d−1.

This is not a claim that a preassigned physical traversal has independent link increments. It says that programmable cross arcs implement exactly the chosen two-sided actions. For instance a state can toggle conjugation by (12) around an inner (123) in S₃; the isolated multiplier of that state is identity in either setting, yet the two outputs are (123) and (132).

More generally, on m lanes use any positive palette sizes aᵢ with aᵢ+aᵢ₊₁≤m: alternate initial and terminal layer intervals. This condition is necessary for completely independent local palettes, since adjacent palettes must be disjoint. For even l=2t the largest such sheet has (floor(m/2)ceil(m/2))^t words, by pairing adjacent positions and applying the two-factor integer product bound. Alternating the two balanced sizes attains it. In particular on three lanes at most ceil(l/2) independent binary sites can coexist with other links fixed, and alternating binary and singleton palettes attain it. Four is the first width that can give a bit on every link.

## Group codes

Put B=1 and make Aᵢ either 1 or a chosen element aᵢ. The attainable marks are exactly the ordered cube products for that binary sheet. For the general group this connects to [Babai–Erdős cube generation](https://www.renyi.hu/~p_erdos/1982-29.pdf). A short proof of the stated constructive bound: for a set of already reachable products S of size s, the average of |S∩Sa| over a∈G is s²/N. Choose a meeting or beating that average and replace S by S∪Sa. If r=N−s, the new deficit is at most r²/N; from s=1 it is at most N(1−1/N)^(2^k) after k links. Therefore 2^k>N ln N suffices. One can choose the translates by scanning the multiplication table and recover any witness by removing the last bit in reverse order.

For a solvable group, take a composition series G₀=1 ◁ G₁ ◁ … ◁ Gᵣ=G with |Gᵢ:Gᵢ₋₁|=pᵢ and choose gᵢ lifting a quotient generator. Every group element has a unique increasing-order product g₁^e₁···gᵣ^eᵣ with 0≤eᵢ<pᵢ, by selecting the last coset and peeling. At i use binary switches marked by the powers gᵢ^(2^j). Restrict to valid digits eᵢ<pᵢ to choose one Hamilton witness per element; unused binary codewords remain legal. If all pᵢ=2 there are no unused codewords, so uniform sampling from the binary sheet is exactly Haar. This says nothing about the law of *all* minimum covers.

## Replay

The script compares the prescribed nested word with direct physical cycle traversal on 5,140 marked covers. Seven finite groups are covered, including S₃, D₈, A₄ and S₄; a separate fixture forces a genuinely conjugating action with identical isolated multipliers.

```js
const perm=(a)=>a.length? a.flatMap((x,i)=>perm(a.filter((_,j)=>i!==j)).map(t=>[x,...t])):[[]];
const comp=(a,b)=>b.map(i=>a[i]), key=a=>a.join(","), id=n=>Array.from({length:n},(_,i)=>i);
const pow=(a,k)=>{let x=id(a.length);while(k--)x=comp(x,a);return x};
const inv=a=>a.map((_,i)=>a.indexOf(i));
const cyc=n=>Array.from({length:n},(_,i)=>(i+1)%n);
const boards=[
  ["C5",[[cyc(5),5]],5],["C7",[[cyc(7),7]],7],
  ["S3",[[cyc(3),3],[[1,0,2],2]],6],["D8",[[cyc(4),4],[[0,3,2,1],2]],8],
  ["A4",[[[1,0,3,2],2],[[2,3,0,1],2],[[1,2,0,3],3]],12],
  ["S4",[[[1,0,3,2],2],[[2,3,0,1],2],[[1,2,0,3],3],[[1,0,2,3],2]],24],
  ["C16",[[cyc(16),16]],16]
];
function run(m,L,lr,windows){
  const d=L+1,N=m*d, mark=new Map(), st=(z,i)=>i*m+z, root=st(0,0);
  for(let i=0;i<L;i++)for(let x=0;x<2;x++){
    const z=windows[i][x],zz=(z+1)%m,[a,b]=lr[i][x];
    mark.set(st(z,i)*N+st(zz,i+1),a);mark.set(st(z,i+1)*N+st(zz,i),b);
  }
  const E=id(lr[0][0][0].length), seen=new Set();
  for(let mask=0;mask<2**L;mask++){
    const X=windows.map((row,i)=>row[(mask>>>i)&1]);
    const S=Array.from({length:N},(_,v)=>st(((v%m)+1)%m,Math.floor(v/m)));
    let left=E,right=E;for(let i=0;i<L;i++){
      const j=(mask>>>i)&1,z=X[i],a=st(z,i),b=st(z,i+1);
      [S[a],S[b]]=[S[b],S[a]];
      left=comp(left,lr[i][j][0]);right=comp(lr[i][j][1],right);
    }
    const visited=new Set();let x=root,acc=E;
    while(!visited.has(x)){
      visited.add(x);acc=comp(acc,mark.get(x*N+S[x])??E);x=S[x];
    }
    if(visited.size!==N||x!==root||key(acc)!==key(comp(left,right)))throw Error("physical routing");
    seen.add(key(acc));
  }
  return [seen,2**L];
}
let checked=0;
for(const [name,chain,n] of boards){
  const E=id(chain[0][0].length), powers=chain.flatMap(([a,p])=>Array.from({length:Math.ceil(Math.log2(p))},(_,j)=>pow(a,2**j)));
  while(powers.length<2)powers.push(E);
  const lr=powers.map(a=>[[E,E],[a,E]]);
  const [S,c]=run(4,lr.length,lr,lr.map((_,i)=>i%2?[2,3]:[0,1]));checked+=c;if(S.size!==n)throw Error(name);
}
const G=perm([0,1,2]),E=id(3);
for(let j=0;j<120;j++){
  const L=2+j%6,lr=Array.from({length:L},(_,i)=>Array.from({length:2},(_,x)=>[G[(j*7+i*5+x)%6],G[(j*3+i*7+2*x)%6]]));
  const [,c]=run(4,L,lr,lr.map((_,i)=>i%2?[2,3]:[0,1]));checked+=c;
}
const a=[1,0,2],b=[1,2,0], result=run(4,2,[[[E,E],[a,inv(a)]],[[b,E],[b,E]]],[[0,1],[2,3]])[0];
if(result.size!==2||!result.has(key(b))||!result.has(key(comp(comp(a,b),inv(a)))))throw Error("conjugating action");
console.log({rootedHamiltonProductsCompared:checked+4,groupsCovered:boards.length,conjugationFixture:result.size});
```
