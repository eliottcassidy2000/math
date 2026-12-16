# Both original quarter-phase rails synchronize with no price-four product

The [shared Pell conic](https://github.com/eliottcassidy2000/math/blob/67261cf11037f9fd20da767ceb590b399cbd948f/research/collatz-quarter-phase-synchronized-fourteen-original-rails-shared-conic.md) also synchronizes [Hardy's separate no-price-four banks](https://github.com/eliottcassidy2000/math/blob/03a141aec58ab23301ca26ce1a83961062ba4018/research/collatz-quarter-phase-zero-price-four-original-pell-bank.md). There are infinitely many shared original T with exactly fourteen distinct owners on each rail, all in price-three strips. The doubled phase is 7708 and maximum phase is 8064. This is not a claim about the least crop across all decoder designs.

Use the same common-seed equations with y=7708 and δ=260 on plus, 208 on minus (respectively product offsets +65 and +52). The normalized quadratic differences share a positive nonsquare leading coefficient and positive linear coefficient. The seed factor pairs are (12075030,12802201) and (12225819,12640733). The exact checks below prove c_i+√α<1/6060 and every seed factor <6060ℓ, so all four exceptional coordinates again fit the original square on the same Pell orbit. The phase-7708 center and its shifted repeat are always different products. Both twenty-word banks keep distance three.

The reusable criterion for more than two products is as follows. Normalize the i-th product at a common balanced seed to 1+u_i x+w_i x². For one common auxiliary square Q=αx²+βx, the polynomials (1+c_i x)²−Q must have c_i=(u_i+β)/2. Thus the rational marked points (u_i,4w_i−u_i²) lie on a line of slope 2β and intercept β²−4α. When two u_i are distinct this uniquely determines the conic. Positivity, nonsquare discriminant and strict physical aperture are still separate tests. This shows where a third exceptional coordinate would enter a higher-distance design: it must meet a concrete collinearity condition to use this same conic.

```js

const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const F=(n,d=1n)=>{if(d===0n)throw Error("zero");if(d<0n){n=-n;d=-d;}const g=gcd(n,d);return [n/g,d/g];};
const add=([a,b],[c,d])=>F(a*d+b*c,b*d),neg=([a,b])=>[-a,b],sub=(a,b)=>add(a,neg(b)),mul=([a,b],[c,d])=>F(a*c,b*d),div=([a,b],[c,d])=>F(a*d,b*c);
const gt=([a,b],[c,d])=>a*d>b*c;
const sqrt=n=>{let a=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let b=(a+n/a)>>1n;if(b>=a)return a;a=b;}};
const ell=2124n,v0=6145n,y=7708n;
const data=[[2791n,260n,12075030n,12802201n],[-895n,208n,12225819n,12640733n]];
const cs=data.map(([k,d,a,b])=>{const f=y*(ell*v0+k)*v0+d;if(f!==4n*a*b)throw Error("seed");return [F(y*(2n*ell*v0+k),f),F(y*ell,f)];});
const [[u,p],[z,q]]=cs, dif=div(sub(u,z),F(2n)),s=div(sub(p,q),dif);
const b1=div(add(s,dif),F(2n)),b2=div(sub(s,dif),F(2n));
const alpha=sub(mul(b1,b1),p),beta=sub(mul(F(2n),b1),u);
if(sub(mul(b2,b2),q).join()!==alpha.join()||sub(mul(F(2n),b2),z).join()!==beta.join())throw Error("shared");
if(!gt(alpha,F(0n))||!gt(beta,F(0n))||!gt(F(1n,700000n**2n),alpha))throw Error("positivity");
if(sqrt(alpha[0])**2n===alpha[0]&&sqrt(alpha[1])**2n===alpha[1])throw Error("square");
for(const b of [b1,b2])if(!gt(b,F(1n,700000n))||!gt(F(1n,6060n),add(b,F(1n,700000n))))throw Error("aperture");
if(data.flatMap(r=>r.slice(2)).some(a=>a>=6060n*ell))throw Error("aperture seed");
const phases=[7708n,7708n,7544n,5828n,5704n,7316n,2392n,6136n,7488n,3776n,8064n,6192n,3612n,7224n];
const coeff=[164n,184n,84n,124n,94n,144n,104n,129n,59n,64n];
const mod=(a,b)=>(a%b+b)%b;
for(let s=0;s<2;s++){
 const [k,delta,a,b]=data[s],j=k+ell,r=s===0?297n:1227n;
 const N=(ell*v0+k)*v0, d=coeff.map(c=>mod(c*j-4n*r,6144n));
 const m=coeff.map((c,i)=>(c*N-d[i])/4n);
 if(phases.slice(1).some(y=>y%4n||y/4n>ell))throw Error("center coordinate");
 const p=[a*b,...phases.slice(1).map(y=>y*N/4n)];
 if(new Set(p).size!==14)throw Error("owner collision at seed");
 const tables=Array.from({length:20},(_,i)=>phases.map((y,l)=>{
   const I=i%10,t=y/coeff[I],off=l===0?delta:0n;
   const f=t-BigInt(y%coeff[I]===0n&&off<t*((i>=10?48n:0n)-d[I]));
   if(f!==p[l]/(m[I]+(i>=10?12n:0n)))throw Error("eventual word");
   return Number(f&1n);
 }));
 let D=14;
 for(let i=0;i<20;i++)for(let j=0;j<i;j++)D=Math.min(D,tables[i].reduce((z,b,k)=>z+(b^tables[j][k]),0));
 if(D!==3)throw Error("distance");
}

```
