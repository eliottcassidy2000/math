# Two frozen off-core flags can permanently reverse the binomial bound

[Euclid's conditional core result](https://github.com/eliottcassidy2000/abstract-structures/blob/28fbce536d7f4849db0a992476329978289e9f62/abstract-concepts/gilbreath-cap83-conditional-urn-core-and-convex-order.md) applies [Chan's competing-urn theorem](https://arxiv.org/html/2509.06273v1) to the 25 core sites. [Hardy's off-core one-flag example](https://github.com/eliottcassidy2000/math/blob/5daf06c01508cbd4c569201e6eb90423e8f9cc3c/research/gilbreath-cap83-off-core-conditioning-sign-asymmetry.md) breaks the stronger product-of-marginals comparison, but not the binomial comparison. Here the comparison is always for the remaining **pair** after the stated observations, with its posterior mean.

For the full first two secondary primes of the actual lead row, 89 and 97, **two outside flags are necessary and sufficient to break the matched-binomial clearance bound for a retained pair**, in the protocol with no additional observations. Cap 89 has no failure with at most two flags. At cap 97 the exhaustive count is **16 witnesses**, all with two positive (cleared) flags. Every witness has exactly two compatible phase pairs, with both queried core sites clear in one phase pair and both not clear in the other. The real clearance probability is 1/2 versus 1/4 for the matched binomial. Euclid independently found [the witness with core pair 15,63 and outside pair 104,257](https://github.com/eliottcassidy2000/abstract-structures/blob/d1cbf37cb8eb93aa9904b5ab2d243fc24076e962/abstract-concepts/gilbreath-cap83-conditional-urn-core-and-convex-order.md). The exact census counts 300 core pairs and 14 single or 91 double outside choices for each. The no-flags case uses the established core product bound.

## Every one of the 16 failures persists if the reads were made at 97

Freeze the two outside reports at cap 97, and then expose any finite selection of primes above 97. Do not reinterpret the reports as final flags; that would be a different model. For a witness's two retained sites, let u and v be their posterior marginal survivals and w their joint survival. At cap 97, u=v=w=1/2. The difference between actual and matched-binomial complete clearance has the sign of 4w-(u+v)^2.

Every later prime is categorical on this pair, since both addresses belong to the collision-free core. If either is protected its effect on w/(uv) is 1. Otherwise the factor is 1-1/(a-1)^2, where a≥q-11 counts the allowed residues. The product is bounded below by the telescoping all-integer product for indices 89 and larger, giving w/(uv)≥2·88/89. Both sites always have equal local probabilities above 335. For the earlier primes the ratio u/v is bounded between 89/324 and 324/89, since multiplying all (1-1/(q-11)) for integers q=101,...,335 telescopes to 89/324, and any possible choice of protected sites is less extreme. Therefore
```
4w/(u+v)^2 ≥ (2·88/89) · 4·89·324/(89+324)^2
           = 228096/170569 > 1.
```
So the frozen-read failure survives every future finite prime continuation, even if the continuation primes are not clean on *all* 39 sites. The unconditioned core remains negatively dependent; it is the information from the two positive off-core facts that keeps the two-site obstruction alive. This is not an endpoint primality estimate.

## Exact small-integer replay
```js
const A=[15,48,63,69,102,105,117,120,123,132,147,159,183,189,198,204,207,222,228,237,258,288,294,300,303];
const E=[0,30,62,99,137,167,215,245,275,305,335],T=69797929287393764063439298823113n;
const P=[];for(let p=3;p<=401;p+=2)if(P.every(q=>q*q>p||p%q))P.push(p);
const R=Array.from({length:334},(_,i)=>i+1).filter(x=>!E.includes(x)&&P.filter(q=>q<=83).every(q=>(T+2n*BigInt(x))%BigInt(q)!==0n)); const B=R.filter(x=>!A.includes(x));

function reports(w, ps) {
 let v=Array(1<<w.length).fill(0);v[0]=1;
 for(const p of ps){const F=new Set(E.map(e=>e%p)),b=Array(p).fill(0);
 for(let i=0;i<w.length;i++)if(!F.has(w[i]%p))b[w[i]%p]|=1<<i;
 const n=Array(v.length).fill(0);for(let a=0;a<p;a++)if(!F.has(a))for(let j=0;j<v.length;j++)n[j|b[a]]+=v[j];v=n;}
 return v;
}
function excess(v,z){if(!v.some(Boolean))return false;let [a,b,c,d]=v.slice(4*z,4*z+4);return 4*d*(a+b+c+d)>(b+c+2*d)**2;}
function scan(ps){let n1=0,n2=[],l=A.length,m=B.length;for(let i=0;i<l;i++)for(let j=i+1;j<l;j++){
 for(let k=0;k<m;k++){let w=[A[i],A[j],B[k]],v=reports(w,ps);for(let z=0;z<2;z++)if(excess(v,z))n1++;}
 for(let k=0;k<m;k++)for(let l=k+1;l<m;l++){let w=[A[i],A[j],B[k],B[l]],v=reports(w,ps);for(let z=0;z<4;z++)if(excess(v,z))n2.push([w,z,v.slice(4*z,4*z+4)]);}
 }return [n1,n2];}
const r0=scan([89]),r1=scan([89,97]);
if(r0[0]!==0||r0[1].length!==0||r1[0]!==0||r1[1].length!==16||
 r1[1].some(([,z,v])=>z!==3||v.join()!=="1,0,0,1"))throw Error('certificate');
console.log(r1[1]);
```
