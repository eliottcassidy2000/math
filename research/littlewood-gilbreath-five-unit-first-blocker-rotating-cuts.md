# The first wheel blocker at the five-unit Gilbreath threshold

For a prime q≥11 with q≡1 mod 3, cap the input half-gaps at q+5 and consider a run of positive multiples of q in the second normalized absolute-difference row. The [five-unit break](https://github.com/eliottcassidy2000/math/blob/7b557b79bfe3dabe26bc810631676514ad098172/research/littlewood-gilbreath-odd-prime-four-unit-ceilings-five-unit-break.md) gives no uniform cap across q for admissible shapes. For each fixed q, let p be the **first odd prime not dividing q+8**. Then the run length is at most **20p/7+8** for actual consecutive primes, and hence O(log q). The coefficient 20/7 is sharp for admissible shapes as p tends to infinity. Its realization on consecutive primes is conditional on Dickson, not established here.

## The actual recurrent states, not an arbitrary periodic guess

The alternating first differences are r and q+r for 0≤r≤4, and a positive output word has a long step, so its input lies on the named shores [1,5] and [q+1,q+5]. Store the current half-gap a, the next rail (short or long), and the residue z of the current endpoint after translating the missing mod-3 class to zero. The preceding endpoint z−a and the current endpoint z must both be nonzero. A step to b adds b to z and flips the rail. For q≡1 mod 3 the labeled graph is independent of q. The exact check below gives no directed cycle except the two reverse four-cycles at r=1, with half-gap word (3,q+4,q+5,4). Neither can connect by a directed path to the other, and any allowable walk has at most six vertices outside its cyclic part, including a walk with no cycle. To bound this last number it suffices to check simple paths: remove all completed laps of a visited cycle while retaining all outside vertices.

## Rotating the four cuts

The four half-offsets within a block are 0, 3, q+7, 2q+12 and the block advance is S=2(q+8). Modulo p, multiplication by S permutes all residues. Write j=S⁻¹ mod p. The visits to any fixed missing residue have four chronological hit indices in a period of 4p; changing the residue only rotates those hits by whole blocks. For residue zero they are, on the circle of circumference one,
```
0,  -3j/p + 1/(4p),  j/p - 1/2,  4j/p - 1/(4p)   (mod 1).
```
This follows by solving tS+offset=0 separately at the four positions, and tagging each solution by its within-block position 0, 1, 2 or 3. Reversing the word reflects the circular gaps.

With x=j/p, drop the ±1/(4p) corrections first. The largest possible circular gap of {0,−3x,x−1/2,4x} is **5/7**, achieved at x=3/7 and 4/7. Between breakpoints where two points coincide any cyclic gap is affine. All the breakpoints are multiples of 1/168, since each comes from a linear equation with slope difference in {1,3,4,7} and intercept integral or half-integral. The short integer replay checks the maximum exactly. Moving each point by at most 1/(4p) expands any empty arc by at most 1/(2p), so the largest gap G between hit indices is ≤20p/7+2.

A periodic gap substring with all its sites avoiding the missing class fits between two successive hits, so contains at most G−2 raw gaps. Add six possible off-cycle raw gaps, and subtract two to count second-row outputs. For an actual start ≤p, note p≤q (q cannot divide q+8); a high input half-gap at least q+1 occurs among the first three inputs, after which the marked primes are all >p. Dropping those first three raw inputs suffices. The exceptional starts ≤3 cannot begin such a run because the first input triple has output <q. These estimates give the stated slightly rounded +8 allowance. Finally the product of all odd primes less than p divides q+8; the usual Chebyshev lower bound for the logarithm of that product gives p=O(log q).

## Sharp coefficient

For each large prime p choose an allowed inverse j within O(1) of 3p/7, excluding 0 and the value which would make q≡0 mod p. Choose q prime in the corresponding class mod p by CRT and Dirichlet, with q≡−8 modulo every other odd prime ≤4p+20. Then p is the first blocker. A largest empty arc mod p supplies (20/7)p−O(1) consecutive positive outputs using the pure cycle. At every smaller or larger tested odd prime dividing q+8 the entire cycle uses just the residues {0,3,−1,−4}, a proper subset (including at 3). Primes beyond the chosen bound cannot be covered by this many marked sites. Thus the word is admissible at every prime. For actual consecutive primes, the same conditional composite-guard transfer as in the five-unit proof is required.

Both this construction and [the linked Collatz rotating-cut paper](https://github.com/pml777/collatz-cycle-bound) keep a named clock rather than an unmarked count: the phase order matters even when all four cells or all rotation phases are eventually visited. The additive prime-wheel argument here is not an integer-descent or Collatz-cycle estimate.

```js
function board(q,r){
const A=Array.from({length:10},(_,i)=>i<5?i+1:q+i-4);
const V=A.flatMap(a=>[1,2].flatMap(z=>[0,1].filter(l=>(z-a)%3!==0).map(l=>[a,z,l])));
const E=V.map(([a,z,l])=>V.flatMap(([b,y,h],i)=>(Math.abs(a-b)===r+q*l&&(z+b)%3===y&&h===1-l)?[i]:[]));
return [V,E];}
function audit(q,r){
const [V,E]=board(q,r), cycles=[];
for(let u=0;u<V.length;u++){
 function go(path){ for(const v of E[path.at(-1)])if(v===u)cycles.push(path);else if(v>u&&!path.includes(v))go([...path,v]); }
 go([u]);
}
const c=V.map((_,i)=>cycles.findIndex(W=>W.includes(i)));
let spare=0;
function tr(u,W,old,n){
 if(W.includes(u))return;
 let k=c[u]; if(k>=0&&old>=0&&k!==old)throw Error("cycles communicate");
 let m=n+(k<0?1:0);spare=Math.max(spare,m);
 for(const v of E[u])tr(v,[...W,u],k<0?old:k,m);
}
for(let i=0;i<V.length;i++)tr(i,[],-1,0);
return [cycles.map(W=>W.map(i=>V[i][0])),spare];
}
for(let r=0;r<5;r++){
 const [W,n]=audit(13,r);
 if(n!==[3,6,4,3,4][r])throw Error("collar");
 if(r===1 ? W.map(w=>w.join()).join("/")!=="3,4,18,17/3,17,18,4" : W.length)
  throw Error("cycles");
}
let best=0;
for(let j=0;j<=168;j++){
 const A=[0,-3*j,j-84,4*j].map(a=>(a%168+168)%168).sort((a,b)=>a-b);
 best=Math.max(best,A[1]-A[0],A[2]-A[1],A[3]-A[2],168+A[0]-A[3]);
}
if(best!==120)throw Error("circle limit");
```
