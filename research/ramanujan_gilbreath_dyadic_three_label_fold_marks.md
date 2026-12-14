# Exactly three labels: the sparsest deep affine Gilbreath reads

The [two-prefix wheel inverse](https://github.com/eliottcassidy2000/math/blob/2219ec91064ebdc2561f0ab0eea9de0582db3e54/research/ramanujan_gilbreath_signed_threshold_octagon_two_block_inverse.md) is exact for bounds on two signed prefix heights. On an increasing label tape a genuine depth-d fold gate never has a two-coordinate affine read when d≥2. **It has a three-coordinate affine read only at a power of two, and every power of two admits one in a strict chamber.** The stencil is necessarily ±(1,−2,1) on the equally spaced endpoint/midpoint triple. This supplies a genuine bridge to the two-prefix inverse when the midpoint is locked, for that read on its specified sign chamber.

## Necessity: a binary mask plus two affine moments

Write D(x)_i=|x_(i+1)−x_i|. On any strict sign chamber the depth-d gate is a linear form g in its d+1 input labels. The extreme coefficients are ±1, from the unique extreme paths. Modulo 2 all choices of sign vanish, so g reduces to the binomial row of (1+X)^d; its odd support has size 2^popcount(d), since (1+X)^(2^j)=1+X^(2^j) in characteristic 2. For an increasing label tape D is ordinary first difference at the first step. Translating the labels or adding a small affine trend in their indices therefore does not change any depth≥2 read: the first changes nothing, and the second adds a common constant to every first gap. Thus sum(g_j)=sum(jg_j)=0.

Two distinct nonzero sites cannot satisfy both moments. If there are only three, the parity rule forces d to be a power of two. With extreme coefficients ±1, opposite signs would force the third coefficient to vanish. Same signs force the third coefficient to be ∓2 and force its position to be d/2. The conclusions also hold for the limiting coefficient of any adjacent strict chamber at a tied tape, not for an unspecified derivative at a tie.

## Sufficiency: parity-stream doubling with strict signs

Use positive gaps as the input at depth one. We build a gap word A of length n=2^k for which all comparisons through D^(n−1) are strict and the top gradient in its gaps is (−1) on the first half and (+1) on the second half. For n=2 use A=(1,2). For doubling choose a second word L=C−A with C=1+max A; its gaps are positive and its gradient is the negative of A's. Put H=M A with integer M>max L. Every row inside L has entries at most max L. Every row inside A through its top is strictly positive and integral, so every row inside H has entries at least M. Interleave low and high starting with L.

On a row whose entries alternate strictly between the low and high banks, two ordinary absolute differences give |x_(i+2)−x_i|: the intervening local extremum cancels. Therefore after 2j steps the interleave consists exactly of D^j L and D^j H. All odd intermediate comparisons are strict from high-low separation, and all even ones are strict by the induction on the two separate words. The final comparison subtracts the low top from the high top. As the low branch has the negative gradient, the final gradient is the original gradient copied onto both parities, which is the desired first-half/second-half step. Integrating the gaps gives a strictly increasing label tape, where the full depth-2n gradient telescopes to the endpoint/midpoint stencil. The same construction can use even gaps by rescaling; it does not assert the labels are prime.

## Actual prime replay and scope

Among the 5,132 odd primes below 50,000, there are 445 strict three-label depth-4 cones; for example (127,131,137,139,149) has depth-4 value 2 and stencil (1,0,−2,0,1). At depth 8 the specified lexicographic infinitesimal perturbation finds four three-label chambers (starting at 7963, 9241, 10891, 17737), but none of their original cones is strict. At depth 16 the minimum in that same selected chamber is eight labels. These are bounded replays, not prime sparsity asymptotics. At a strict marked cone with its midpoint fixed, its read really does reduce to a sum of the two signed endpoints; enforcing other fold signs remains a separate issue, as in the [genuine shallow frontier](https://github.com/eliottcassidy2000/math/blob/7b14415685c5d051a87bcdac297fdcb070721433/research/gilbreath_genuine_shallow_fold_wheel_frontier_exact_counts_20261214.md). The synthetic doubling shows exactly how the dyadic Rule 90 mask can retain an integer marked midpoint even though it disappears mod 2.

```js

function primes(N){let B=new Uint8Array(N+1),p=[];for(let x=2;x<=N;x++)if(!B[x]){p.push(x);for(let y=x+x;y<=N;y+=x)B[y]=1;}return p;}
function rows(x,K){
 let n=x.length,v=Float64Array.from(x),g=Array.from({length:n},(_,i)=>{let a=new Int32Array(K+1);a[0]=1;return a;});
 let out=[], strict=Array(n).fill(true);
 for(let d=1;d<=K;d++){
  for(let i=0;i<n-d;i++){
   let a=g[i],b=g[i+1],h=v[i+1]-v[i],s=h>0?1:-1; // if h=0, lex infinitesimal sign is -a[0]
   strict[i]=strict[i]&&strict[i+1]&&h!==0;if(!h)s=-Math.sign(a[0]);v[i]=Math.abs(h);
   for(let j=d;j>=0;j--)a[j]=s*((j?b[j-1]:0)-a[j]);
  }
  out.push(Array.from({length:n-d},(_,i)=>[v[i],Array.from(g[i].slice(0,d+1)),strict[i]]));
 }
 return out;
}
const p=primes(50000).slice(1),K=16,data=rows(p,K);
let res=[];
for(let d=1;d<=K;d++){
 let R=data[d-1],min=99,count=0,at=-1,tri=0,tstrict=0,witness=[];
 for(let i=0;i<R.length;i++){
  let g=R[i][1],s=g.filter(Boolean).length;
  if(g.reduce((a,b)=>a+b,0)!==0||d>=2&&g.reduce((a,b,j)=>a+b*j,0)!==0)throw Error("moments");
  for(let j=0;j<=d;j++)if((g[j]&1)!==+((j&d)===j))throw Error("lucas");
  if(s<min){min=s;count=0;at=i;}if(s===min)count++;
  if(s===3){tri++;if(R[i][2])tstrict++;if(d===8)witness.push([p[i],p[i+d/2],p[i+d],R[i][0],R[i][2]]);if(d&(d-1)||Math.abs(g[d/2])!==2)throw Error("3-point");}
 }
 res.push([d,min,count,tri,tstrict,p[at],R[at][0],witness]);
}
console.log({n:p.length,res});


function constructed(n){
 if(n===2)return [1n,2n];
 const A=constructed(n/2),max=A.reduce((x,y)=>x>y?x:y),L=A.map(x=>max+1n-x),M=L.reduce((x,y)=>x>y?x:y)+1n;
 return A.flatMap((x,i)=>[L[i],M*x]);
}
for(let n of [2,4,8,16,32,64,128]){
 let v=constructed(n),m=v.length,g=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>+(i===j)));
 for(let t=1;t<m;t++){
  for(let i=0;i<m-t;i++){
   const h=v[i+1]-v[i];if(!h)throw Error("tie");
   const s=h>0n?1:-1;v[i]=s===1?h:-h;g[i]=g[i].map((a,j)=>s*(g[i+1][j]-a));
  }
 }
 if(g[0].some((a,j)=>a!==(j<n/2?-1:1)))throw Error("construction");
}
console.log("strict dyadic constructions through depth 128");

```
