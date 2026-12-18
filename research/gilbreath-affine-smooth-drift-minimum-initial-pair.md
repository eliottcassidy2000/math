# Minimum initial gaps attained by a smooth variable drift

The [drift-30 minimum](https://github.com/eliottcassidy2000/math/blob/40dede8d8ebe570be823566234213c7b89c8869d/research/gilbreath-affine-drift30-global-initial-height.md) identifies the only possible initial gap pair at the variable-drift lower bound 18. That bound is attained: take mask 23, heights U=12,V=18, and the following explicit positive drift. Let L be the lcm of p−1 over primes 7≤p≤4096 and put
```
h = 2^(1+L−330743092) · 3^(1+L−45155858) · 5^(L−157031612).
```
The lcm exceeds all three exponents being subtracted (already the primes through 43 suffice).
Every finite prefix is admissible at every prime. The drift is very large; no minimum drift is claimed.

At primes dividing h the block drift vanishes, and each full block translates by the initial total 120. If p|h but p∤120, successive block starts cover all residues, so h must be 5-smooth. This is why ordinary CRT on the drift integer alone does not give an all-prime construction. At 2 and 3 all initial offsets vanish; at 5 the prefix offsets omit a residue and every block repeats the residues because 120≡0. The exponents of 2,3,5 in h are all positive.

At primes p∤30, use the [five discriminant shifts](https://github.com/eliottcassidy2000/math/blob/de107f674a8db230dfd0d36925706fe35b077cee/research/gilbreath-affine-mask23-minimum-normalized-height.md) with D=(V−U)/h=6/h. By Fermat, the displayed smooth drift gives D≡2^330743092 3^45155858 5^157031612 modulo every tested prime. The five-shift Weil tail supplies a surviving start for p>4096. The whole finite calculation through that cutoff is:
```js
const cap=4096,C=new Uint8Array(cap+1);
function pow(x,n,p){let y=1;for(;n;n>>=1,x=x*x%p)if(n&1)y=y*x%p;return y;}
const mod=(x,p)=>(x%p+p)%p;
for(let p=2;p<=cap;p++)if(!C[p]){
 for(let j=p*p;j<=cap;j+=p)C[j]=1;
 if(p<7)continue;
 const D=pow(2,330743092,p)*pow(3,45155858,p)%p*pow(5,157031612,p)%p, s=[0,1,2,3,3];
 const a=s.map((u,r)=>mod(r*(r-8)+8*D*(r-2*u),p));
 const Q=new Uint8Array(p).fill(1);for(let i=0;i<p;i++)Q[i*i%p]=0;
 let good=false;
 for(let c=0;c<p;c++)if(a.every(v=>Q[(v+c)%p])){good=true;break;}
 if(!good)throw Error('prime '+p);
}
```
All statements are about wheel admissibility, not actual prime runs.
