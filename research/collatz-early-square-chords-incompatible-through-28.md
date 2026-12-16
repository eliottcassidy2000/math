# Two early square-marked joins cannot share a seed through length 28

Use the positive shortcut and the exact [single-landing square compiler](https://github.com/eliottcassidy2000/math/blob/1aaf629926b15b7d2c948dae3a62624c511e3a68/research/collatz-first-two-landings-fresh-rival-raw-square-exact-horizons.md). Write n=B−5 with B=8^k m, k≥7, m>0 and m≡1 mod 8. For either unit lane B≡1 or 2 mod 3, there is **no single B** with fresh smaller rivals at both of the first two landings, each of length ≤28 and with each raw rival-plus-landing sum a square. This does not exclude longer joins or nonunit B.

For each tape, use the cited exact height and square filters. Its inverse divisions impose a named class B≡R mod r, with r a power of three. Two such classes can agree only if the residues match modulo the smaller power. The separate square filters leave the following numbers of possible tapes at length at most 28:

| B mod 3 | first landing | second landing | compatible ternary pairs |
|---|---:|---:|---:|
| 1 | 113 | 9 | 0 |
| 2 | 4702 | 474 | 0 |

So it is not enough to retain separate horizon optima or even the entire set of accepted lengths at each landing. On these two named rows, the common ternary guard already rules out the joint square mark before one needs to study simultaneous quadratic values. The replay uses the same complete affine pruning with cutoff 28 and explicitly checks the precision precondition in the square filter on every candidate.

```js

function scan(z,p,q,L){const B0=2n**21n, good=[];const P=Array.from({length:L+3},(_,i)=>3n**BigInt(i));const pow=Array.from({length:L+3},(_,i)=>2n**BigInt(i));const inv=(a,m)=>{let [x,y,c,d]=[a,m,1n,0n];while(y){let q=x/y;[x,y,c,d]=[y,x%y,d,c-q*d]}return (c%m+m)%m};let max=l=>L-l;
function dfs(a,b,d,h,w){
 let l=w.length,g=P[Math.min(h,z===7?1:2)];if(b%g)return;
 if(a<d){if(a*B0+b>=(B0-5n)*d)throw Error('contractor not yet below at lower endpoint');let r=P[Math.max(0,h-(z===7?1:2))],R=r===1n?0n:((-b/g*inv((a/g)%r,r))%r+r)%r;good.push({l,w,R,r,h,a,b,d,z});}
 else{if(a*B0+b<(B0-5n)*d)throw Error("exceptional slope "+w);if(max(l)>0){let D=pow[max(l)], Q=P[max(l)], pa=a*D,pb=D*(b-d)+d*Q,pd=d*Q;if(pa>=pd&&pa*B0+pb>=(B0-5n)*pd)return;}}
 if(l===L)return;
 dfs(2n*a,2n*b,d,h,w+"0");dfs(2n*a,2n*b-d,3n*d,h+1,w+"1");
}
dfs(2n*p,-2n*BigInt(z)*q,q,0,"0");return good;}

const mod=(x,p)=>(x%p+p)%p;
function pw(x,n,p){let r=1n;for(;n;n>>=1n,x=x*x%p)if(n%2n)r=r*x%p;return r}
const cache=new Map;
function factors(n){
 if(cache.has(n))return cache.get(n);
 let m=n,out=[];
 for(let p=3n;p*p<=m;p+=2n)if(m%p===0n){let e=0;while(m%p===0n){m/=p;e++}out.push([p,e]);}
 if(m>1n)out.push([m,1]);cache.set(n,out);return out;
}
function guard(w,j){
 const q=2n**BigInt(j),D=w.d/q,C=(w.b-BigInt(w.z)*w.d)/q;
 if(!C)throw Error("zero shadow needs its own precision");
 let c=C,v=0;while(c%2n===0n){c/=2n;v++}if(v>=17)throw Error("precision");
 if(v%2||mod(c*D,8n)!==1n)return 2n;
 for(const [p,e] of factors(2n**BigInt(w.l)+3n**BigInt(w.h))){
  let v=0,c=C;while(v<e&&c%p===0n){v++;c/=p;}
  if(v!==e&&(v%2||pw(mod(c*D,p),(p-1n)/2n,p)!==1n))return p;
 }
 return 0n;
}
const L=28,S=[scan(7,3n,2n,L),scan(10,9n,4n,L)];let ledger=[];
for(const lane of [1,2]){
 const good=S.map((v,j)=>v.filter(w=>w.r>1n&&w.R%3n===BigInt(lane)&&guard(w,j+1)===0n));
 const p=[];for(const a of good[0])for(const b of good[1]){const m=a.r<b.r?a.r:b.r;if((a.R-b.R)%m===0n)p.push([a.l,b.l,a.w,b.w,String(a.R),String(b.R)]);}
 ledger.push([good.map(x=>x.length),p.length,p.slice(0,5)]);
}if(JSON.stringify(ledger)!=="[[[113,9],0,[]],[[4702,474],0,[]]]")throw Error(JSON.stringify(ledger));
```
