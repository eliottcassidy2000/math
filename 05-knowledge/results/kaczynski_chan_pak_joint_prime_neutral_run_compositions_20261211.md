# Both runs can carry height information while the four-prime address stays fixed

Euler's variable-length neutral tape improves the fixed-order four-prime height exponent by allowing the A-runs to grow. Allowing **both** runs to grow and preserving only the moduli actually read by the derivative raises that exponent to
\[
 \frac{\log_2 \sigma}{4}=0.09049795\ldots,\qquad
 \sigma^6=\sigma^5+1,\quad \sigma>1.
\]
More precisely, for any fixed reserve fraction η∈(0,1) and every sufficiently large tournament order N there are Ω_η(N^(-1/2)·2^((1−η)N log₂(σ)/4)) separated height bands sharing the same low classes at 2,3,5,7, each carrying the full higher-lift menu, with a linear reserve for the CRT dial. All repairs are the same literal +2 arc. No exact absolute placement is claimed.

## Neutrality for only the needed moduli

Use k alternating pairs of runs
\[
 A^{2+12a_1}B^{2+12b_1}\cdots A^{2+12a_k}B^{2+12b_k},
 \qquad a_i,b_i\ge0,\quad \sum(a_i+b_i)=m .
\]
Their length is d=4k+12m. On each labelled bin the update for assigning one fixed letter is an idempotent (including the possibility of failing the first-A constraint, then regarded as zero). Updates on different bins commute. The sum over bins is the letter transfer, and integral projections built by multiplying each idempotent or its complement split it into eigenvalues 0,...,4. The second and fourteenth transfer powers agree mod (4,3,5,7): nonunit powers have already vanished, and periods of units divide 12. Thus every tape has one common forward state at these moduli, that of (AABB)^k. Direct finite replay gives preperiod one and periods 4,3,5,21 there. Take k=1 modulo 420 and the state is that of one block.

Append B^48, then a guard w of length zero or one, then the two adjustable runs from [the four-prime address](kaczynski_chan_pak_joint_2357_prime_address_20261211.md). In the row/column bin basis the derivative difference vector for a 12-step boundary move has entries divisible by (32,9,5,7) modulo (128,27,25,49), respectively. The odd-prime divisibilities follow from the unit powers directly; at 2 the valuation ≥5 is verified in all four parity pairs below. Thus the common head state mod (4,3,5,7) is enough to preserve all four derivative offsets (6,2,1,1). Compute the twelve branches using the one-block state and the padding; the replay below gives a valid branch at every residual order. Baseline values agree across tapes mod (4,3,5,7). Pigeonhole at most 16·3=48 possibilities to get the same full low classes mod (64,9,5,7), retaining a fixed fraction of tapes.

## Why variable run boundaries still separate heights

Consider two tapes of equal length d. At the first position i where they differ, the word giving A there also gives A at the next position while the other still gives B: both initial opposite runs have length at least two. There can be no losses in the following positions through i+11, because the longer of the original runs stays in its letter for at least 12 extra positions. The first two advantages have total one-bin weight (1+λ)u_i, where λ=3/4 and u_i=(1/4)λ^(i−1). The largest possible subsequent loss in P_1+P_2 is
\[
 3\sum_{j\ge i+12}u_j=12\lambda^{12}u_i<(1+\lambda)u_i .
\]
An unequal last run cannot be the first differing run, since total lengths were fixed. Thus all leading normalized heights are separated by a constant times λ^d.

The padding B^48 cannot add first-A successes. The subsequent A-run could change such a bit only if its bin missed the head *and* the padding. Keeping the final B-run length at least d+48 likewise protects the last-visit constraints. By the explicit four-bin bounds, their combined normalized error is smaller than the separation: the union-bound coefficient is at most 100000 times λ^(d+48), whereas the leading gap after multiplying by 2832 is greater than 100 λ^d. Consequently the actual height bands are disjoint, including their +2 mates, while the variable boundary has a linear reserve. Real placement is approximate; no target within a band is prescribed exactly.

## Count equal-length tapes

For fixed k,m there are binom(m+2k−1,2k−1) tapes. Let z∈(0,1) solve \(z^2+z^{12}=1\), and ρ=z^12. For 2k independent geometric variables with probability mass (1−ρ)ρ^j, the chance their sum is m equals that binomial times \(z^{4k+12m}=z^d\). When m is an integer within O(1) of 2kρ/(1−ρ), Stirling gives Θ(k^−1/2). Choose k in the progression 1 mod 420 nearest to the desired value below the head budget, and choose m close to this mean. The resulting d is within O(1) of (1−η)(N−10)/2. Thus the number is Ω(z^(-d)/sqrt(d)), giving the stated exponent since σ=z^−2. The remaining width, after the equally long terminal padding, supplies Ω_η(N) slots of the progression r mod 12, enough for any CRT menu within that budget.

## Small exact certificate

The compiler and 36 coefficients are the same as the [four-prime replay](kaczynski_chan_pak_joint_2357_prime_address_20261211.md). This checks the forward periods, the entire dyadic derivative vector, and the twelve suffix choices. For each residual phase the corresponding witness has r≡0, with guard B at even phases and the empty guard at odd phases.

~~~js
const coeff=[[[0,1,0,1],772],[[1,1,0,1],1396],[[0,0,0,1],1060],[[1,0,0,1],2328],[[0,2,0,0],1224],[[1,2,0,0],1800],[[0,1,0,0],4590],[[1,1,0,0],8574],[[0,0,0,0],3129],[[1,0,0,0],6551],[[0,1,1,1],258],[[1,1,1,1],256],[[0,0,1,1],308],[[1,0,1,1],434],[[0,2,1,0],1396],[[1,2,1,0],1248],[[0,1,1,0],4225],[[1,1,1,0],5580],[[0,0,1,0],2358],[[1,0,1,0],3557],[[2,1,0,1],624],[[2,0,0,1],1580],[[2,2,0,0],576],[[2,1,0,0],4560],[[2,0,0,0],4190],[[2,0,1,1],128],[[2,1,1,0],1560],[[2,0,1,0],1256],[[3,0,0,1],312],[[3,1,0,0],576],[[3,0,0,0],768],[[0,0,2,0],226],[[1,0,2,0],176],[[0,1,2,0],434],[[1,1,2,0],256],[[0,2,2,0],128]];
function compiler(data,mod){
let S=0, parts=[], ways=[[],[]], init=[],fin=[];
for(const [type,c] of data){let bins=type.flatMap((n,j)=>Array(n).fill(j)), rad=bins.map(x=>x===3?3:2),len=rad.reduce((a,b)=>a*b,1),acc=1,idx=rad.map(r=>{let old=acc;acc*=r;return old});init.push(S);fin.push([S+len-1,c%mod]);
for(let z=0;z<len;z++)for(let x=0;x<2;x++){let out=[];for(let i=0;i<bins.length;i++){let k=Math.floor(z/idx[i])%rad[i],t=bins[i],a=x===0;let q=t===0?1:t===1?(a||k?1:-1):t===2?(a?0:1):(a?1:k?2:-1);if(q>=0)out.push(S+z+(q-k)*idx[i])}ways[x][S+z]=out}
S+=len;}
const start=()=>Uint8Array.from({length:S},(_,i)=>init.includes(i)?1:0);
const end=()=>{let v=new Uint8Array(S);for(let [i,c] of fin)v[i]=c;return v};
const row=(v,x)=>{let o=new Uint8Array(S);for(let i=0;i<S;i++)if(v[i])for(let j of ways[x][i])o[j]=(o[j]+v[i])%mod;return o};
const col=(v,x)=>Uint8Array.from({length:S},(_,i)=>ways[x][i].reduce((a,j)=>a+v[j],0)%mod);
const rows=(v,w)=>[...w].reduce((a,c)=>row(a,+(c==="B")),v);
const cols=(v,w)=>[...w].reverse().reduce((a,c)=>col(a,+(c==="B")),v);
const dot=(v,w)=>v.reduce((a,t,i)=>a+t*w[i],0)%mod;
return {S,start,end,row,col,rows,cols,dot,read:v=>init.reduce((a,i)=>a+v[i],0)%mod};
}
const mods=[128,27,25,49], tab=[["B",0,11,[64,18,10,7]],["",0,1,[64,9,15,21]],["B",0,1,[64,18,15,35]],["",0,3,[64,9,15,7]],["B",0,3,[64,18,10,28]],["",0,5,[64,9,15,21]],["B",0,5,[64,18,15,7]],["",0,7,[64,9,15,21]],["B",0,7,[64,18,10,35]],["",0,9,[64,9,15,7]],["B",0,9,[64,18,15,28]],["",0,11,[64,9,15,21]]];
for(const [m,p] of [[4,4],[3,3],[5,5],[7,21]]){
 const C=compiler(coeff,m),v=C.rows(C.start(),"AABB");
 if(v.join()!==C.rows(v,"AABB".repeat(p)).join())throw Error([m,p]);
}
const C2=compiler(coeff,128);
for(let u=0;u<2;u++)for(let v=0;v<2;v++){
 const a=C2.cols(C2.end(),"A".repeat(36+u)+"B".repeat(48+v));
 const b=C2.cols(C2.end(),"A".repeat(48+u)+"B".repeat(36+v));
 if(b.some((z,i)=>(z-a[i])%32))throw Error([u,v]);
}
for(let i=0;i<12;i++){
 const [w,u,v,check]=tab[i];
 if((w.length+u+v)%12!==i)throw Error("phase");
 const nums=mods.map(m=>{
  const C=compiler(coeff,m),head="AABB"+"B".repeat(48)+w;
  const f=(r,s)=>C.dot(C.rows(C.start(),head+"A".repeat(r)+"B".repeat(s)),C.end());
  return (f(48+u,36+v)-f(36+u,48+v)+m)%m;
 });
 if(nums.join()!==check.join())throw Error([i,nums,check]);
}
~~~
