# The least-gap 0110 chart: sort the CRT bank instead of expanding it

Extend [Nemenyi's joint plateau census](https://github.com/eliottcassidy2000/math/blob/1fd4ef95e2c82ed3696070e8f29b7f95780b1273/research/collatz-0110-critical-height-plateau-joint-binary-ternary-census.md). Keep the same marked sites, cap 6.93m, and prior all-parameter exclusion below t=2^24. Deepen the forward certificate to 60 binary digits and the paired reverse certificate to 26 odd steps each. The first unresolved parameter is now
```
t = 87,016,317,390,309,608,448
m = 25,339 + 24,576 t .
```
This also exceeds the separate assumed m>=2^64 cutoff. It is a stronger finite exclusion for the chart of width less than 6.93m, not an actual orbit or a bound at unrestricted width.

The forward bank has 173,569 classes mod 2^60, each with an unbounded interval starting at its first nonnegative representative. The paired reverse bank reduces to 51,106 distinct residues modulo 8·3^25, with the same interval property. Every (t) in either bank is 0 mod 8. Their product has 8,870,417,314 classes mod 2^60·3^25, but a quadratic-size expansion is unnecessary.

## Exact least representative, with an optional cutoff

Write t=f+2^60 K in the selected binary class. A reverse class has form 8r, so
```
K ≡ I(r−f/8)  (mod 3^25),     I=(2^57)^(-1) mod 3^25.
```
Sort the reverse values Ir once on the circle. For a cutoff T, the first legal multiplier is K0=max(0,ceil((T−f)/2^60)). The next occupied point on the circle at or after I f/8+K0 gives the minimizing K for this binary class, including a possible wrap. One lower-bound search per binary class replaces all pair comparisons. The winner has binary residue 547204544796085248, multiplier 75, and (t/8) mod 3^25 =110588300175.

The mod-5 sidecar in 144→1440 still sees all five lifts: the underlying CRT period has only prime factors 2 and 3 and every class is an unbounded progression. This is why a joint height/phase constraint is different from an actual new constraint at a named collision.

To replay copy the two compiler functions exact and calc from Nemenyi's pinned note (everything in the code block before const F=exact). Append:
```js
function inv(a,b){let c=1n,d=0n,m=b;while(b){const q=a/b;[a,b]=[b,a-q*b];[c,d]=[d,c-q*d];}return(c%m+m)%m;}
function lb(a,x){let l=0,r=a.length;while(l<r){let m=(l+r)>>1;if(a[m]<x)l=m+1;else r=m;}return l;}
const T=((1n<<64n)-25339n+24575n)/24576n;
function combine(ff,rr,p2,p3,T){
 const D=p2/8n,I=inv(D,p3),Q=rr.map(x=>x*I%p3).sort((a,b)=>a<b?-1:a>b?1:0);
 let best=null,win=null;
 for(const f of ff){const shift=(f/8n)*I%p3,K=T>f?(T-f+p2-1n)/p2:0n,key=(shift+K)%p3,j=lb(Q,key),near=Q[j]??Q[0],k=K+(near-key+p3)%p3,t=f+p2*k;
 if(best===null||best>t){best=t;win=[f,k,(t/8n)%p3].map(String);}}
 return [String(best),win];
}

const F=exact(60,693n,100n,1n<<24n,20_000_000),R=calc(26,693,100);
const P2=1n<<60n,P3=3n**25n;
if(F.exceed||F.leaves.length!==173569||F.leaves.some(x=>x[2]!=="0"||x[3]!==null||BigInt(x[0])%8n)||
   R.A.some(x=>x[1]!==8n*P3||x[2]!==0n||x[3]!==null||x[0]%8n))throw Error("bank");
const ff=F.leaves.map(x=>BigInt(x[0])),rr=[...new Set(R.A.map(x=>String(x[0]/8n)))].map(BigInt);
if(rr.length!==51106)throw Error("reverse count");
const w=combine(ff,rr,P2,P3,T),v=combine(ff,rr,P2,P3,1n<<24n);
if(String(w)!=="87016317390309608448,547204544796085248,75,110588300175"||String(w)!==String(v))throw Error(w);
```
