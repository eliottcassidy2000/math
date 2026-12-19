# Every proper rational ray in the Rule 126 single-seed cone is sparse and aperiodic

For a fixed reduced rational slope a/b with 0<a<b, sample the publicly specified single-seed Rule 126 diagram at x=floor(at/b), t≥0. The sampled bits have limiting live density zero but are not eventually periodic. By symmetry the same holds for the reflected ray. The extreme rays x=±t are always live. This extends the [fixed-column result](https://github.com/eliottcassidy2000/math/blob/2cabe41cf4b32fcfbd30a2248c262decc8a2cc26/research/rule126-dyadic-live-column-stern-brocot-count.md) and distinguishes the moving characteristic from other linear paths.

There is an exact finite carry graph for each slope. In the block 2^k≤t≤2^(k+1)−1, the rays x=floor(t/2) and x=floor(t/3) have 1+ceil(k/2) and F_(k+1) live sites respectively (F_1=F_2=1). For slope 1/7 the sequence starts 1,1,1 and obeys A_k=A_(k−1)+A_(k−3). These are different sparsities even though all have density zero in t.

## Carry graph

Put L=2^k and d=2L−1−t. In the right half of the cone, 0≤x≤t, the independent right domino lobe gives the same condition as for a fixed column: x=d+2j+ε with ε in {0,1}, j≥0, and d&j=0. The reset d=0 also satisfies the condition. This is valid even for x≥L: j is still at most L−1−d because x≤t. Substitute x=floor(at/b). With a remainder r in [0,b−1], the two integers d,j satisfy

    (a+b)d+2bj = 2aL−a−h,  where h=b ε+r is in [0,2b−1].

Each bit of d and j now chooses one of the distinct weights 0, A=a+b, C=2b. There are k bits, and the offset state starts at c=a+h. Reading the bits from least to most significant, weight w gives c'=(c+w)/2 only when c+w is even. The final state must equal 2a. All states fit in [0,a+2b−1]. Every accepting path gives one distinct time: d fixes t; then x fixes j, ε, r and h. Conversely the displayed equation for an accepting path implies exactly that x, so there is no overcount. For 1/3 the accepting component has edges 2→4 and 4→{2,4}; the only initial states that reach 2 are 2 and 4. This gives the Fibonacci recurrence. For 1/2, the accepting edges are 1→2, 2→1, 4→{2,4} (the extra vertex 0 cannot be reached from the allowed initial states), so the two-cycle contributes one path and the exits from 4 contribute ceil(k/2). For 1/7, the relevant 3-cycle 2→8→4→2 plus the loop at 8 gives the stated recurrence with starts 2,4,8.

## No full binary-growth component

If A is odd, even c has at most two outgoing edges, and odd c at most one. A set in which every vertex has both branches staying inside could contain only even c. Following the weight-zero branch repeatedly then forces c=0. But state 0 also has successor b, a nonzero integer; repeatedly halving it cannot stay even. Thus there is no nonempty full two-branch set.

If A is even, a and b are both odd by reducedness. Delete the odd states, which are dead because all weights are even. Since C≡2 mod 4, at most two choices from any even c reach even successors. If A≡0 mod 4, both choices are available only at c≡0 mod 4 and include the weight-zero branch. As before, following it forces c=0, but the other branch from zero leads to A/2≠0. If A≡2 mod 4, both choices are available only at c≡2 mod 4 and are weights A and C. Repeatedly taking C gives c_n=C+(c_0−C)/2^n; remaining integral indefinitely forces c_0=C. The other branch from C goes to (C+A)/2≠C because a<b. Again there is no full two-branch set.

In a finite graph of outdegree at most two with no such set, there is a finite uniform H so that every state has at most 2^H−1 paths of length H: successively remove vertices that lack two successors in the remaining set. Therefore the block count is O_(a,b)(λ^k) for some 1<λ<2. Summing dyadic blocks and using partial blocks bounded by the full block gives zero limiting density. Each reset row is full inside the cone, so there are infinitely many 1s. The combination excludes eventual periodicity.

This is a rational line-section statement for Rule 126's particular seed, not a law for arbitrary slopes or Rule 30's prize column. In the archive it uses the same [marked Stern address](https://github.com/eliottcassidy2000/math/blob/b8e2a70db05f1b1e31f4acc2d5be3ab85f8cd9b4/01-canon/theorems/THM-4057-stern-brocot-depth-pullback-and-rational-edge-tournament-gauge.md), but now with an affine digit constraint instead of a fixed column.

```js
function ray(a,b,k){
 const U=2*b+a-1;
 let p=Array(U+1).fill(0n);
 for(let c=a;c<=U;c++)p[c]=1n;
 for(let n=0;n<k;n++){
  let q=p.map(()=>0n);
  for(let c=0;c<=U;c++)for(const w of [0,a+b,2*b])
   if((c+w)%2===0)q[(c+w)/2]+=p[c];
  p=q;
 }
 return p[2*a];
}
const bit=1n<<1200n, cap=(bit<<1201n)-1n;
const F=x=>(((x<<1n)|x|(x>>1n))^((x<<1n)&x&(x>>1n)))&cap;
const xs=[];
for(let b=2;b<=12;b++)for(let a=1;a<b;a++)xs.push([a,b]);
let z=bit,L=1,k=0,counts=xs.map(()=>0n),checks=0;
for(let t=0;t<1024;t++,z=F(z)){
 if(!t)continue;
 if(t===L){counts.fill(0n);}
 for(let i=0;i<xs.length;i++){
  const [a,b]=xs[i];
  if(z&(bit<<BigInt(Math.floor(a*t/b))))counts[i]++;
  checks++;
 }
 if(t===2*L-1){
   for(let i=0;i<xs.length;i++)if(ray(...xs[i],k)!==counts[i])
    throw Error([xs[i],k,String(counts[i])]);
   L*=2;k++;
 }
}
let a=1n,b=1n,c=1n;
for(let k=0;k<40;k++){
 if(ray(1,2,k)!==1n+BigInt(Math.ceil(k/2))||ray(1,3,k)!==a||
    ray(1,7,k)!==c)throw Error(k);
 [a,b]=[b,a+b];
 c=k<2?1n:c+ray(1,7,k-2);
}
console.log(checks); // 67518
```
