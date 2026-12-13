# Modulo-three four-point reads already recover every binary seam mask from 16 rows

For arbitrary covector assignments on F₂^n, n≥4, two binary additive-seam masks with identical named affine two-plane totals modulo three are equal. No common baseline, sparsity, or agreement of rows is required. This closes the unconditional binary case left open by the [odd-torsion and sparse recovery proof](https://github.com/eliottcassidy2000/math/blob/347b87865c460fde0e1410b21c803b4dc8326cc3/research/additive_seam_four_point_odd_modulus_and_sparse_recovery_20261213.md). It does not claim arbitrary binary graphs are recoverable, or recover the invisible covector gauge.

## Plane parity constrains the possible potential

The exact mod-three kernel for arbitrary real-address weights reduced modulo three has the form
    A_xy−B_xy = f(x)+f(y)   in F₃.
Partition the addresses into P, N, Z where f is +1, −1, and 0. The pair toggles between binary masks iff the potential sum is nonzero. In a two-plane with a positive vertices, b negative vertices and c zero vertices, the number of toggled pairs has parity
    binom(a,2)+binom(b,2)+c(a+b).
It must be even because both masks have even plane totals as integers.

If three plane vertices are in Z, so is the fourth (one nonzero potential would toggle three pairs). Thus nonempty Z is an affine subspace, by closure under sums of three points. If two plane vertices are in Z and two outside it, the outside potentials have opposite signs: like signs would toggle five pairs, opposite signs four. If Z is proper and its direction contains two independent d,e, fix x outside Z and apply this fact to each of d,e,d+e using a pair in Z in the corresponding direction and its parallel pair starting at x. Moving by any of these three directions must flip the sign at x. But composing d and e preserves the sign. Hence either f vanishes identically, or Z has size at most two.

## Extend the two signs across the punctures

On a plane disjoint from Z, parity requires an even number of positive signs: an odd number gives a 3+1 split with three toggled pairs. Encode the two signs by one binary bit. Choose any affine hyperplane H containing Z (or any H if Z is empty). On the opposite half H' the bit is everywhere defined and has zero sum on each affine plane, so it is an affine function there. Let L be its linear part on the common tangent space. For distinct x,y in H−Z, choose x',y' in H' with x'+y'=x+y. The four points form a plane disjoint from Z. It forces the difference of the bits at x,y to be L(x+y). So the bit on H−Z has the same tangent linear part as on H', with possibly another constant. The two expressions extend to one affine bit on the whole space.

If the extended bit is constant, one of P,N has at least q−2 points. Otherwise each is a full half minus at most two points. In either case one has at least q/2−2 points. Inside P, A−B is −1 in F₃, so because A and B are binary values one mask is identically zero there. Inside N the roles reverse. Thus some binary seam would have a good (no bad-pair) clique of size at least q/2−2.

## The polar clique cap finishes the inverse

In dimension n the physical lift (x,L_x) lives in a nondegenerate split quadratic space of dimension 2n, with good pairs characterized by Q of the difference equal to one. A good clique of size 2n+3 would, after anchoring at one point, give 2n+2 vectors with polar Gram I+J (zero diagonal, off-diagonal one). This matrix is invertible in even size over F₂, impossible in dimension 2n. Yet q/2−2>2n+2 for n≥5. This contradiction forces f=0 for n≥5. The sharp n=4 case is checked by five linear systems below.

Thus a trit per four-point read is enough for arbitrary binary seams at these sizes, despite failure on arbitrary binary graphs. The proof recovers the comparison mask, not a particular covector representative in its invisible gauge.

## The sharp 16-row endpoint

The parity reduction and affine extension cover n=4 as well. Up to affine relabeling and swapping signs (which swaps the two masks), all nonzero potentials have five forms: the extension is constant with zero set of size 0 or 1, or affine nonconstant with zero set of size 0, 1, or 2. A two-point zero set has opposite extended signs at its two sites, since translating by their difference flips the sign outside. Normalize the zero sites to the first 0, 1, or 2 binary addresses, and the nonconstant extension to the low bit.

For a fixed potential table, feasibility is a binary *linear* problem in the two covector arrays. If f(x)+f(y)=0, require equality of the two physical edge comparisons. Otherwise the integer mask difference is forced to +1 or −1, so require both comparisons separately. The five systems are inconsistent, as shown by this exact check (the pivot counts reached before contradiction are 86, 58, 67, 75 and 81). No search over boards is needed.

```js
function solve(n,tab){
 let q=1<<n,N=2*q*n,row=new Map();
 const enc=(x,y,L)=>{let d=x^y,b=0n;
 for(let j=0;j<n;j++)if(d>>j&1)b|=(1n<<BigInt(n*(x+q*L)+j))|(1n<<BigInt(n*(y+q*L)+j));
 return b};
 const run=(bits,r)=>{while(bits!==0n){const k=bits.toString(2).length-1;if(row.has(k)){const old=row.get(k);bits^=old[0];r^=old[1];}else{row.set(k,[bits,r]);return true;}}return r===0};
 for(let x=0;x<q;x++)for(let y=x+1;y<q;y++){const s=(tab[x]+tab[y])%3,A=enc(x,y,0),B=enc(x,y,1); if(s===0? !run(A^B,0):!run(A,s===2?1:0)||!run(B,s===1?1:0))return {possible:false,rank:row.size};}
 let v=0n;const P=b=>{let p=0;while(b){b&=b-1n;p^=1}return p};
 for(let k=0;k<N;k++)if(row.has(k)){const [b,r]=row.get(k);if(P(v&b)!==r)v|=1n<<BigInt(k);}
 return {possible:true,rank:row.size,witness:Array.from({length:2*q},(_,i)=>Number(v>>BigInt(n*i)&BigInt(q-1)))}
}
for(const [linear,z] of [[0,0],[0,1],[1,0],[1,1],[1,2]]){
 const n=4,q=1<<n, f=Array.from({length:q},(_,x)=>x<z?0:1+(linear?x&1:0));console.log({linear,z,result:solve(n,f)});
}

```

At eight rows the result is false, even with exact plane totals. Two physical masks, with lexicographic unordered edge bits, are 268428807 and 268427673; both have exact named-plane table (4,4,4,6,4,4,4,6,4,4,2,6,4,4) in normal-then-side order. The following complete-image enumeration (rank 18) reproduces this example. So 16 is the sharp threshold.

```js
function eight() {
 const n=3,q=8,E=[]; for(let x=0;x<q;x++)for(let y=x+1;y<q;y++)E.push([x,y]);
 const row=Array.from({length:q*n},(_,p)=>E.reduce((m,[x,y],i)=>(((x===(p/n|0)||y===(p/n|0))&&((x^y)>>(p%n)&1))?m|(1<<i):m),0));
 const a=new Map();for(let b of row)while(b){let j=31-Math.clz32(b);if(a.has(j))b^=a.get(j);else{a.set(j,b);break;}}
 const P=[];for(let h=1;h<q;h++)for(let s=0;s<2;s++)P.push(E.reduce((m,[x,y],i)=>pop(x&h)%2===s&&pop(y&h)%2===s?m|(1<<i):m,0));
 function pop(x){let k=0;while(x){x&=x-1;k++;}return k;}
 const sig=b=>P.reduce((v,p)=>3*v+(pop(p&b)%3),0);
 const basis=[...a.values()], seen=new Map();let z=(1<<E.length)-1;
 for(let i=0;i<1<<basis.length;i++){const s=sig(z);if(seen.has(s))return {rank:a.size,iteration:i,s,mask1:seen.get(s),mask2:z,totals:[seen.get(s),z].map(v=>P.map(p=>pop(v&p)))};seen.set(s,z);let w=i+1;z^=basis[31-Math.clz32(w&-w)]||0;}
}
console.log(eight());

```
