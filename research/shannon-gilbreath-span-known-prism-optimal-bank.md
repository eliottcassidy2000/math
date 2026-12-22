# Free endpoint span saves exactly one faulted interval

Extends Fermat's [eleven-gap prism bank](https://github.com/eliottcassidy2000/math/blob/a1b72b5e719ab531e639ef21fc9b1084c4e2b3ab/research/fermat-gilbreath-actual-prime-eleven-gap-optimal-prism-bank.md). Ordered prime residues modulo 12 and **exact total span** are now free, trusted data; individual interval sums are still subject to one arbitrary wrong answer. All queries are fixed and physical intervals are read once.

## Theorem
For actual consecutive-prime windows, the optimum is 8 interval reads on five half-gaps and 17 on eleven. On eleven gaps the queries all have length 2, 3 or 4; on five gaps a length-one query is necessary to attain 8. More generally for unrestricted positive integral tapes with arbitrary fixed coordinate residues, the optimum on 6k−1 gaps is 9k−1. For k≥2, lengths 2,3,4 suffice. This latter construction works on actual primes as well, but the matching actual-prime lower bound for k>2 is not claimed.

## Lower bound
Represent half-gap intervals as differences of prefix heights H_i. A known total span fixes H_L−H_0, so residual errors between two possible height vectors live on a quotient graph identifying 0 and L to a single hub. Fermat's interior singleton witnesses already respect both free data (they do not change the total span). It remained to witness the fused hub, which may not be treated as two unrelated free endpoints.

The following actual consecutive-prime pairs have identical ordered residues mod 12 and identical total span, but their relative interior heights differ by a constant, while both endpoints agree after normalization. Hence only intervals crossing the hub's cut can distinguish them.

* Five gaps: start 4493, half-gaps (7,3,2,1,2), apex 3; start 2789, half-gaps (1,3,2,1,8), apex 5. Both spans 30.
* Eleven gaps: start 39341177, half-gaps (15,6,4,8,4,3,8,7,5,7,11), apex 1; start 7719401, half-gaps (3,6,4,8,4,3,8,7,5,7,23), apex 7. Both spans 156.

Trial division of every integer in each window verifies adjacency. All L−1 interior vertices and the one fused hub therefore have degree ≥3, even for apex-only decoding with one wrong answer; degree ≤2 lets the two reports be made identical by one lie each. The sum of degrees forces ceil(3L/2) = 9k−1. For arbitrary positive tapes the same singleton and hub witnesses follow from Fermat's generic open-chamber construction: use the cut in the quotient, lift it with equal values at both endpoints, and perturb by a multiple of the residue modulus. This preserves span and residues while changing the apex.

## Upper bound
On five gaps take [[0,4],[1,3],[1,4],[1,5],[2,4],[2,5],[3,5],[2,3]]. On eleven take [[0,3],[1,3],[1,4],[1,5],[2,5],[2,6],[3,7],[4,8],[5,9],[6,9],[6,10],[7,10],[7,11],[8,10],[8,11],[9,11],[2,4]]. After identifying endpoints both are 3-edge-connected. On the five-gap window the length 2–4 candidate bank consists of nine edges; every edge touches an interior site of degree precisely three, so deleting any one violates the lower bound even if other free data are used. Length 1 is needed to save an edge.

For general k≥2 use the original Fermat chain of triangular prisms: each six-site block has the nine edges of lengths 2,3,4. At each interface remove (2,4),(3,5) on the left and (0,2),(1,3) on the right, replacing by edges from left positions 2,3,4,5 to positions four places later. Original graph is cubic and 3-edge-connected by Fermat's proof. Remove (0,2),(0,4) of the first block and add (2,4), then identify endpoints. Number of edges is 9k−1. In any cut, normalize the common endpoint color to 0. The change can decrease cut size only if both 2 and 4 have color 1; then it decreases by 2. The minimum original cut subject to these colors and both endpoints 0 is exactly 6 for every k≥2. Below is a finite-state certificate of that infinite assertion; the min-plus transfer stabilizes after k=4. Thus new cut sizes are ≥3.

With one wrong edge, the median of signed sums along three edge-disjoint paths from the fused hub to each vertex recovers the exact height. For edges originally incident at L, subtract or add the trusted H_L−H_0 offset beforehand.

## Replay
```js
const P=[];for(let u=0;u<6;u++)for(let v=u+2;v<Math.min(u+5,6);v++)P.push([u,v]);
const L=new Set([2,9]),R=new Set([16,23]),bit=(m,x)=>(m>>x)&1;
const c=(m,l,r)=>P.filter(([a,b])=>!(l&&L.has(6*a+b))&&!(r&&R.has(6*a+b))).reduce((s,[u,v])=>s+(bit(m,u)^bit(m,v)),0);
const join=(m,n)=>[2,3,4,5].reduce((s,u)=>s+(bit(m,u)^bit(n,u-2)),0);
let d=Array.from({length:64},(_,m)=>!bit(m,0)&&bit(m,2)&&bit(m,4)?c(m,0,1):99),prev;
for(let k=2;k<=5;k++){
 const z=Array.from({length:64},(_,n)=>Math.min(...d.map((v,m)=>v+join(m,n))));
 if(Math.min(...z.map((v,n)=>!bit(n,5)?v+c(n,1,0):99))!==6)throw Error("cut");
 if(k===5&&z.some((v,i)=>v!==prev[i]))throw Error("state not stable");
 prev=z; d=z.map((v,n)=>v+c(n,1,1));
}
const prime=n=>{if(n<2)return false;for(let p=2;p*p<=n;p++)if(n%p===0)return false;return true};
const apex=t=>{while(t.length>1)t=t.slice(1).map((v,i)=>Math.abs(v-t[i]));return t[0]};
for(const [starts,tapes,apices] of [
 [[4493,2789],[[7,3,2,1,2],[1,3,2,1,8]],[3,5]],
 [[39341177,7719401],[[15,6,4,8,4,3,8,7,5,7,11],[3,6,4,8,4,3,8,7,5,7,23]],[1,7]]
]){
 const A=tapes.map((t,b)=>{let p=[starts[b]];for(let g of t)p.push(p.at(-1)+2*g);for(let n=p[0];n<=p.at(-1);n++)if(prime(n)!==p.includes(n))throw Error("adjacency");if(apex(t)!==apices[b])throw Error("apex");return p});
 const J=A[0].length-1;
 for(let i=0;i<=J;i++)if(A[0][i]%12!==A[1][i]%12)throw Error("residue");
 for(let u=0;u<=J;u++)for(let v=u+1;v<=J;v++){const hub=x=>x===0||x===J;if((A[0][v]-A[0][u]!==A[1][v]-A[1][u])!==(hub(u)!==hub(v)))throw Error("cut witness")}
}
const E=[[0,4],[1,3],[1,4],[1,5],[2,4],[2,5],[3,5],[2,3]];
for(let m=1;m<16;m++){const b=x=>x===0||x===5?0:bit(m,x-1);if(E.filter(([u,v])=>b(u)!==b(v)).length<3)throw Error("five cut")}
```

The fusion is a trusted arithmetic constraint, not a deletion of arbitrary edges. The hidden hub remains an indispensable degree-three object. This is a finite interior-apex information theorem, not an infinite leading-wall proof.
