# Cap 86: collision groups reduce the two first 5/13 cylinders to two candidates

This follows the [all-word cap-85 exclusion](https://github.com/eliottcassidy2000/abstract-structures/blob/b37fcdd240194cfc6ac4c9af259f4706fc469f0b/research/collatz-first-71-cylinders-double-square-sources-excluded-through-85.md). On the two first length-71 cylinders, **no pair of square rivals is possible through cap 86 on the named integral 5/13 corridor ray**. Without restricting to that ray, the present certificates leave two cap-86 pairs, one on each cylinder. Neither is a witness.

Strip paired final E moves from any even square source, so both words may be taken to end in OEO. Search the full inverse space on each of the marked ternary cylinders, not just extensions of the old joins. On the common refined seed parameter, test the two sources and both chords together at modulus 81 and every prime 5 through 101. The 137 pairs newly retained at cap 86 divide as follows:

| v | New pairs after the initial screen | Difference of squares | Larger direct residue checks | One simple root collision | Not excluded by these unrestricted certificates |
|---:|---:|---:|---:|---:|---:|
| 693064755647 | 73 | 22 | 42 | 8 | 1 |
| 7208444259323 | 64 | 16 | 34 | 13 | 1 |

The two remaining length pairs are (86,85) and (73,86), respectively. Among the 21 stationary reads on the [named integral ray](https://github.com/eliottcassidy2000/math/blob/90b505bf80d8f515a806b03fc23de5a07063308b/research/hardy-collatz-71-shared-join-square-source-extensions-through-15.md), the single prime **139**, with seed x≡49, is the only one that kills *all nine* pairs left by the preliminary bound, direct residue scan and collision-factor search through 50,000. Seven of these nine can instead be killed by a larger simple root-collision prime as in the table. The stationary read only certifies the named ray; the seven large-prime certificates do not use it.

## The root groups

Number the four forms rival 5, rival 13, chord 5, chord 13. Grouping the exhibited simple-collision certificates by the two forms gives:

| Pair of forms | First cylinder | Second cylinder |
|---|---:|---:|
| rival 5 and chord 5 | 3 | 2 |
| rival 5 and chord 13 | 1 | 5 |
| rival 13 and chord 5 | 1 | 1 |
| rival 13 and chord 13 | 3 | 5 |

No exhibited certificate here needs a collision between the rival forms themselves. This is a grouping of certificates, not an exclusivity claim about which other collisions could also reject a pair. Work with the affine numerators a x+b and c x+e and retain denominators d,f. At p where a,c,d,f are units, a simple factor p of b c−e a forces a common root, and the ratio (c/f)/(a/d) is a nonsquare iff a c d f is. Because legal marked seed refinements change x by powers of 2 and 3 only, reduction at such p sees exactly the same root after changing to the common parameter. Two square values would force both numerators to vanish modulo p², which is impossible. This keeps the root, unit ratio and valuation separate, as in the [joint-conic atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/landing-cylinder-overlap-and-joint-square-conic.md).

Three archive transfers: [marked CRT phase](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3ae21655ad12a79287af77a18982f6cda1638f56/sources/project11-raw-ferrers-residue-crt-splitting.md) keeps the common address; [bounded terminal banks](https://github.com/eliottcassidy2000/math/blob/6271807d3d2e9fbbfb790dfc1860b7eee7a4cb76/research/gilbreath-seven-hulls-499-wheel-optimal-terminal-offset-bank.md) distinguish a cheap audit from the underlying global claim; [the marked trace lift](https://github.com/eliottcassidy2000/math/blob/dd3c16c0e1c1d05a1fa292fef8b79d6814be5f75/research/collatz-8191-square-sharp-degree312-three-digit-lift.md) separates a digit-level collision from a higher precision obstruction.

## Replay

Define makeRaw(V,LAST) using the exact inverse OEO recurrence in the [individual rival audit](https://github.com/eliottcassidy2000/math/blob/221a23e89d48647e014239f14080577464347299/research/collatz-71-cylinders-first-square-rival-address-and-responsive-root.md). Set n0=1019+512·3^14·12+8192·3^14·V and G=8192·3^42 in its search, return run(A0[0][0],[5,13],3,LAST), and use the same hit tuple format. The entries array is the 21 stationary pairs from Hardy's pinned ledger. The replay verifies each of the seven large-prime certificates by trial division and the collision identity. In the preliminary bounded factor search any remaining factor at most 50,000² is prime: all possible smaller prime divisors have been removed.

```js
const md=(a,m)=>(a%m+m)%m;
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
function inv(a,m){let z=0n,v=1n,b=m;for(a=md(a,m);a;){let q=b/a;[b,a]=[a,b%a];[z,v]=[v,z-q*v];}if(b!==1n)throw Error("inverse");return md(z,m);}
function pp(n){for(let p=2;p*p<=n;p++)if(n%p===0)return false;return n>1;}
const mods=[81,...Array.from({length:101},(_,i)=>i+1).filter(p=>p>=5&&pp(p))];
const tests=mods.map(p=>[BigInt(p),Uint8Array.from({length:p},(_,i)=>+Array.from({length:p},(_,j)=>j*j%p).includes(i))]);
const S=8192n*3n**42n,Z=1019n+512n*3n**14n*12n,F=[[113n,85n,32n],[27875n,44143n,8192n]];
function scan(raw,V){
 const X0=Z+8192n*3n**14n*V;
 function addr(q){const [j,L,h,w,,, ,aa,bb,dd]=q;let [a,b,d]=[aa,bb,dd].map(BigInt),t=gcd(gcd(a,b),d);a/=t;b/=t;d/=t;
  const g=gcd(a*S,d),m=d/g,n=a*X0+b;if(n%g)throw Error("bad");
  const r=m===1n?0n:md((-n/g)*inv(a*S/g,m),m);
  return {j,L,w,a,b,d,r,m};
 }
 const p=raw.filter(x=>x.j===5).flatMap(x=>x.hits.map(addr));
 const q=raw.filter(x=>x.j===13).flatMap(x=>x.hits.map(addr));
 const out=[];let both=0;
 for(const x of p)for(const y of q){
   const low=x.m<y.m?x:y,high=x.m<y.m?y:x;if((x.r-y.r)%low.m)continue;both++;
   const w=X0+S*high.r,s=S*high.m, A=[[x.a,x.b,x.d],[y.a,y.b,y.d],...F];
   const W=A.map(([a,b,d])=>{if((a*w+b)%d||a*s%d)throw Error("integral");return [(a*w+b)/d,a*s/d];});
   if(tests.every(([m,Q])=>{
    const T=W.map(([b,a])=>[Number(md(b,m)),Number(md(a,m))]),p=Number(m);
    return Q.some((_,t)=>T.every(([b,a])=>Q[(b+a*t)%p]));
   }))out.push({x,y,W,A});
 }
 return {both,out};
}

{
const md=(x,p)=>(x%p+p)%p;
function pow(a,e,p){let b=1n;for(a=md(a,p);e;e>>=1n,a=a*a%p)if(e&1n)b=b*a%p;return b;}
function factorsBound(N){let n=N<0n?-N:N;if(!n)return [];const R=[];for(const p of trial){if(p*p>n)break;if(n%p===0n){let e=0;while(n%p===0n){n/=p;e++;}R.push([p,e]);}}
if(n>1n&&n<=LIMIT*LIMIT)R.push([n,1]);return R;}
const LIMIT=50000n,s=new Uint8Array(Number(LIMIT)+1),trial=[];for(let p=2;p<s.length;p++)if(!s[p]){trial.push(BigInt(p));for(let j=p*p;j<s.length;j+=p)s[j]=1;}
const M=trial.filter(p=>p>=5n&&p<=997n).flatMap(p=>p<=97n?[p,p*p]:[p]).sort((a,b)=>a<b?-1:1);
const mods=M.map(n=>[n,Number(n),new Set(Array.from({length:Number(n)},(_,i)=>i*i%Number(n)))]);
function root(n){if(n<=0n)return 0n;let a=0n,b=n+1n;while(a+1n<b){const t=(a+b)/2n;if(t*t<=n)a=t;else b=t;}return a;}
function gcd(a,b){return b?gcd(b,a%b):a<0n?-a:a;}
function simple(q){
 const W=q.W.map(z=>z.map(BigInt)),[[b,a],[d,c]]=W,g=gcd(a,c),i=a/g,j=c/g,h=root(i),k=root(j),N=j*b-i*d;
 if(h*h===i&&k*k===j&&N!==0n&&(N<0n?-N:N)<k*root(b)+h*root(d))return ["bound",String(N)];
 for(const [n,p,Q] of mods){const A=W.map(([b,a])=>[Number(md(b,n)),Number(md(a,n))]);let ok=false;
  for(let z=0;z<p&&!ok;z++)ok=A.every(([b,a])=>Q.has((b+a*z)%p));
  if(!ok)return ["mod",p];}
 const A=q.A.map(z=>z.map(BigInt)), choices=[];
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){
  if(i===2&&j===3)continue;
  const [a,b,d]=A[i],[c,e,f]=A[j],z=b*c-e*a;
  for(const [p,k] of factorsBound(z))if(k===1&&p>=5n&&a*c*d*f%p&&z%(p*p)&&pow(a*c*d*f,(p-1n)/2n,p)===p-1n)choices.push([String(p),i,j]);
 }
 if(choices.length)return ["collision",...choices];return null;
}

const extra=[[["1597619",1,3],["173384413",1,3],null,["1898539",1,3]],[null,["267253087",0,3],["1637617",1,3],["27212011",0,3],["192173",1,2]]];
function valid(q,p,i,j){
 p=BigInt(p);for(let d=2n;d*d<=p;d++)if(p%d===0n)return false;
 const [a,b,d]=q.A[i].map(BigInt),[c,e,f]=q.A[j].map(BigInt),n=b*c-e*a;
 return a*c*d*f%p!==0n&&n%p===0n&&n%(p*p)!==0n&&pow(a*c*d*f,(p-1n)/2n,p)===p-1n;
}
const todo=[];
for(const [k,V] of [693064755647n,7208444259323n].entries()){
 const raw=makeRaw(V,86),z=scan(raw,V),w=z.out.filter(q=>Math.max(q.x.L,q.y.L)===86);
 const C={bound:0,mod:0,collision:0,extra:0,open:0};let m=0;
 for(const q of w){const r=simple(q);if(r){C[r[0]]++;continue;}todo.push(q);
  const e=extra[k][m++];if(e){if(!valid(q,...e))throw Error("collision");C.extra++;}else C.open++;}
 if(m!==extra[k].length||[z.both,z.out.length,w.length].join()!==["8339,187,73","11256,159,64"][k]||
 [C.bound,C.mod,C.collision,C.extra,C.open].join()!==["22,42,5,3,1","16,34,9,4,1"][k])throw Error("counts");
}
const common=entries.filter(([p,x])=>todo.every(q=>q.A.slice(0,2).some(row=>{
 const [a,b,d]=row.map(BigInt);return pow((a*BigInt(x)+b)*d,BigInt((p-1)/2),BigInt(p))===BigInt(p-1);
})));
if(JSON.stringify(common)!=="[[139,49]]")throw Error("stationary bank");
}
```
