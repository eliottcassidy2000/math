# The atomic four-cell circuit lifts to a sharp signed height bound, but not at twice the scale

The [atomic parity circuit](https://github.com/eliottcassidy2000/math/blob/e17f0b328347449808df5617aa653c4f7e855e3c/research/ramanujan-gilbreath-parity-three-four-circuit-classification.md) is 1+X³+(1+X)³+X(1+X)=0 over F₂. The [all-width version](https://github.com/eliottcassidy2000/math/blob/6d4be7a6a344a1abd15d3deb73e750c0b3dd2386/research/gilbreath-atomic-four-strip-exact-width-rank.md) preserves this rank connection at dyadic scales. At scale one, the same four *physical marks* admit a sharp one-sided integer comparison. This is not an infinite-prime-wall bound.

## An exact height envelope conditioned on the signs and wheel

Let D be adjacent absolute differences, and take a top four-word (a,b,c,d). Keep a,d and e=|c−b|; write c=b+σe with σ∈{−1,+1}. The fourth atomic mark is h=D³(a,b,c,d). The first difference row is (|a−b|, e, |c−d|). Therefore the reverse triangle inequality, twice, gives
```
h ≤ ||a−b|−|d−c|| ≤ |a−b−(d−c)| = |a−d+σe|.
```
This is sharp for prescribed a,d,e,σ without bounding the two missing heights: choose b sufficiently large that b>a+e and b+σe>d+e. Both intermediate gaps then exceed e and every comparison above is equality. Forgetting σ gives the exact unrestricted bound |a−d|+e.

If these are consecutive prime half-gaps starting at p and all five endpoints are larger than the wheel primes, the endpoints at fixed σ are
```
p, p+2a, p+2a+2b, p+2a+4b+2σe, p+2a+4b+2σe+2d.
```
For a finite odd-prime wheel, discard a sign if no residue b can keep the entire list nonzero at some prime. At every odd prime ℓ≥5, the first two endpoints are fixed units (a necessary premise), and the remaining three exclude at most three b residues; that prime can *never* discard either sign. At 3 put s=p+2a mod 3 (s=±1). If d=0 mod 3, the last two tests coincide and both signs pass. Otherwise the fourth endpoint must be −d mod 3, forcing b=σe−d−s. The third endpoint is then nonzero exactly when
```
σe ≠ d−s mod 3.
```
Thus one mod-3 sign read already gives **the entire fixed-wheel bound**, no matter how many odd primes are added. If a sign survives, CRT supplies one progression for b through the whole wheel, and moving arbitrarily far along it achieves the corresponding integer bound. The fixed-endpoint wheel model thus has an exact maximum, not merely an upper bound. It is not a construction of consecutive prime tuples, and the assertion can fail if a top-gap cap prevents moving far out. A parity test alone sees neither orientation.

Example: at p=31 the consecutive half-gaps are (3,2,1,2). With a=3,d=2,e=1, the unsigned ceiling is 2. Modulo 3 only σ=−1 fits, and the true ceiling becomes 0 without reading b or c separately. In the finite replay through 2,000,000 (148,923 starts above 13), the unsigned bound proves h≤1 at 3,660 starts. The exact wheel bound proves this at **7,031** starts, decreases the upper bound at **13,148** starts, and agrees with the true h at 28,234. The actual h≤1 count is 46,962; this is a partial certificate.

## A genuine consecutive-prime obstruction to dyadic scaling

At scale two the analogous three retained marks are a₀, a₆ and (D²a)₂. At prime 331 the next seven half-gaps are (3,5,1,2,3,4,3), from 331,337,347,349,353,359,367,373. Both endpoint gaps are 3 and the middle second difference is 0, but (D⁶a)₀=2. Thus the equality-plus-zero certificate fails on *consecutive primes* as soon as one tries the dyadic dilation, though the parity cancellation remains exact. Through 2,000,000, 1,689 windows have the equal endpoints and zero middle at this scale; 573 have an even output ≥2, with a maximum of 8. This supplies a concrete obstruction to transferring a sharp local integer bound by substituting X² into a parity proof. A future height transfer needs other marks or a separate prime inequality, not more copies of the same parity circuit.

The technique uses the same distinction as the [latest unit half-gap CRT restriction](https://github.com/eliottcassidy2000/math/blob/9a5902e29f44bf44a6848cf8a63994138be37d3f/research/gilbreath-unit-half-gap-differences-wheel-15-first-exclusions.md): check all local comparisons against one physical input. There, a word long enough can exhaust an odd wheel. Here the missing input is one residue and there are only three forbidden classes, which gives a sharp barrier already above 3. None of this bounds the leading prime-3 wall for all levels.

## Replay (scale one and two)

```javascript
{
const N=2000000,flag=new Uint8Array(N+1);const prime=[];
for(let p=2;p<=N;p++)if(!flag[p]){prime.push(p);if(p*p<=N)for(let q=p*p;q<=N;q+=p)flag[q]=1;}
const wheels=[[],[3],[3,5],[3,5,7],[3,5,7,11],[3,5,7,11,13]];
const ds=a=>a.slice(1).map((v,i)=>Math.abs(a[i]-v));
function allowed(p,a,d,e,s,l){
 const pp=p%l;
 if((pp+2*a)%l===0)return false;
 for(let b=0;b<l;b++)if((pp+2*a+2*b)%l!==0&&(pp+2*a+4*b+2*s*e)%l!==0&&(pp+2*a+4*b+2*s*e+2*d)%l!==0)return true;
 return false;
}
const hist=wheels.map(()=>[0,0,0,0]), samples=[],total={n:0,cold:0};
for(let i=0;i+4<prime.length;i++){
 const p=prime[i];if(p<=13)continue;
 const g=prime.slice(i,i+5).slice(1).map((q,j)=>(q-prime[i+j])/2);
 const [a,b,c,d]=g,e=Math.abs(c-b);
 const h=ds(ds(ds(g)))[0],raw=Math.abs(a-d)+e;
 total.n++;total.cold+=(h<=1);
 if(h>raw)throw Error('raw');
 let best0=raw;
 for(let k=0;k<wheels.length;k++){
   let bound=-1;
   for(const s of [-1,1])if(wheels[k].every(l=>allowed(p,a,d,e,s,l)))bound=Math.max(bound,Math.abs(a-d+s*e));
   if(h>bound)throw Error('wheel');
   hist[k][0]+=(bound<=1);hist[k][1]+=(bound<raw);hist[k][2]+=(bound===h);hist[k][3]+=bound;
   if(best0>1&&bound<=1&&samples.length<12)samples.push([k,p,g,h,raw,bound]);
   best0=bound;
 }
}
console.log({total,hist,samples});
}
{
const N=2000000,a=new Uint8Array(N+1),p=[];for(let x=2;x<=N;x++)if(!a[x]){p.push(x);if(x*x<=N)for(let j=x*x;j<=N;j+=x)a[j]=1;}
const f=g=>g.slice(1).map((v,i)=>Math.abs(v-g[i]));
const w=[];let m=0,cnt=0,fail=0;
for(let k=1;k+7<p.length;k++){
 const g=Array.from({length:7},(_,i)=>(p[k+i+1]-p[k+i])/2);
 if(g[0]!==g[6]||Math.abs(g[2]-g[3])!==Math.abs(g[3]-g[4]))continue;
 ++cnt;
 let h=g;for(let j=0;j<6;j++)h=f(h);
 if(h[0]>1){++fail;if(w.length<7)w.push([p[k],g,h[0]]);m=Math.max(m,h[0]);}
}
console.log({cnt,fail,m,w});
}
```
