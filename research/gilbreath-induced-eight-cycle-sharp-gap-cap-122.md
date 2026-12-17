# An induced eight-site guard cycle needs a full gap of at least 122

Continue [the sharp six-site cap of 74](https://github.com/eliottcassidy2000/math/blob/e2f3510a1bcda2c56539a6a2f2d1cb11627795ed/research/littlewood-gilbreath-induced-six-cycle-sharp-gap-cap.md), but require the entire two-hit graph on **eight consecutive odd primes** to be a rainbow C8. Edges join sites whose difference in half-gap coordinates is prime and exceeds half the span.

**The sharp all-wheel modular cap is 122 in ordinary prime-gap units.** A consecutive-prime realization therefore needs a gap of at least 122. At that cap there is a single modular half-gap word up to reversal:
```
(6,18,24,61,36,30,6)
```
The half sites are (0,6,24,48,109,145,175,181); the eight guard labels are 109,181,103,139,151,157,97,127. This cap is conditionally sharp for consecutive primes by Dickson's conjecture, not an unconditional occurrence. Neither orientation occurs as eight *consecutive* primes ending by 10⁹; there are 81 prime tuples before the consecutiveness check, and even the closest has eleven extra interior primes.

## Exact scope of the reduction

The midpoint splits the graph into two independent shores, which each have four sites in a C8. A vertex at the exact midpoint would be isolated. An eligible prime guard is odd: eight different prime labels force a span of at least 19 and guards exceed half the span. For an admissible site set, or actual odd primes above 3, at most two residues mod 3 occur. Walking along any edge changes both parity and the residue mod 3. By connectivity both are constant on each shore. Thus the six internal half-gaps are multiples of 6, and the middle half-gap is 1 or 5 mod 6. Exhaust cap 61 with these constraints and with left internal span no greater than right (otherwise reverse), impose a strict midpoint separation, and keep only connected, induced degree-two graphs with all eight labels distinct. Sites must miss a residue at 3, 5, and 7; larger odd primes cannot be filled by eight sites. The actual window starting at 3 has half-span 10, too small to have eight labels.

Conditional occurrence uses the same private-guard CRT as the six-site proof. All wanted offsets form an admissible tuple. For each unwanted interior integer offset choose a distinct private prime >362 and prescribe a start that kills that offset. None of those primes kills a wanted offset. The wanted forms on that progression stay admissible; Dickson would make all eight prime infinitely often, and the forced composites then give consecutiveness. This conditional step is independent of the finite scan.

## Exact geometry replay

```js
function search(k,cap,startBest=cap){
 const lim=(2*k-1)*cap,prime=new Uint8Array(lim+1);prime.fill(1,2);
 for(let p=2;p*p<=lim;p++)if(prime[p])for(let q=p*p;q<=lim;q+=p)prime[q]=0;
 const G=[],a=[0],go=(i,m)=>{if(i===k){G.push({a:a.slice(),m});return;}for(let x=6;x<=cap;x+=6){a.push(a.at(-1)+x);go(i+1,Math.max(m,x));a.pop();}};go(1,0);
 const wp=[3,5,7,11,13,17,19].filter(p=>p<=2*k);let best=startBest,w=[],cnt=0;
 const d=new Int8Array(k),l=new Int32Array(k),e=new Int32Array(k),used=new Int32Array(lim+1);let tick=0;
 for(let i=0;i<G.length;i++){const X=G[i],L=X.a[k-1];
 for(let j=0;j<G.length;j++){const Y=G[j],R=Y.a[k-1],m=Math.max(X.m,Y.m);if(m>best)continue;
  if(L>R)continue; // for L=R both orientations allowed; deduplicate at end
  for(let g=R-L+1;g<=best;g++){if(g%6!==1&&g%6!==5)continue;
   const H=L+R+g;if(H<19)continue;
   const half=H>>1;d.fill(0);let ok=true;tick++;
   for(let r=0;r<k&&ok;r++){let dd=0;
    for(let c=0;c<k;c++){const z=L+g+Y.a[c]-X.a[r];if(z>half&&prime[z]){if(used[z]===tick||++d[c]>2||dd>=2){ok=false;break;}
      used[z]=tick;if(dd++)e[r]=c;else l[r]=c;}}
    if(dd!==2)ok=false;
   }
   if(!ok)continue;
   // Every right degree is now 2 by edge count. Follow one alternating component.
   let a0=0,c0=l[0],vis=1;
   for(;;){let nr=0;while(nr===a0||(l[nr]!==c0&&e[nr]!==c0))nr++;
    if(vis>>nr&1)break;vis|=1<<nr;a0=nr;c0=l[nr]===c0?e[nr]:l[nr];
   }if(vis!==(1<<k)-1)continue;
   const v=[...X.a,...Y.a.map(q=>q+L+g)];
   if(wp.some(p=>new Set(v.map(q=>q%p)).size===p))continue;
   const M=Math.max(g,m),row=v.slice(1).map((x,i)=>x-v[i]);
   if(M<best){best=M;w=[];}
   w.push(row);cnt++;
  }
 }}
 return {k,cap,best,w,cnt};
}
const r=search(4,61);
if(r.best!==61||JSON.stringify(r.w)!=="[[6,18,24,61,36,30,6]]")throw r;
console.log(r);
```

## Prime cutoff at the sharp cap

The allowed starting classes mod 210 are 101,131 forward and 137,167 reversed. After sieve primes ≤67 the candidate counts above 67 are 33311,33198,33164,33259. There are respectively 25,21,16,19 prime tuples, with minimum numbers of intervening primes 12,13,12,11. Small starts are checked separately. Miller–Rabin is only a safe compositeness prefilter here: every surviving wanted prime and each counted interior prime is checked by trial division.

```js
function check(off){
const H=362,B=10**9,P=[];for(let j=2;j<=67;j++)if(!P.some(p=>p*p<=j&&j%p===0))P.push(j);
function trial(n){if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;}
function prime(n){
 if(n<2)return false;for(const p of P){if(n===p)return true;if(n%p===0)return false;}
 let N=BigInt(n), d=N-1n,s=0;while(!(d&1n)){d/=2n;s++;}
 for(let a of [2n,3n,5n,7n,11n]){let b=1n,k=d;for(;k;k/=2n,a=a*a%N)if(k&1n)b=b*a%N;
  if(b===1n||b===N-1n)continue;let Q=false;for(let i=1;i<s;i++){b=b*b%N;if(b===N-1n){Q=true;break;}}
  if(!Q)return false;
 }return true;
}
const R=Array.from({length:210},(_,r)=>r).filter(r=>off.every(z=>[2,3,5,7].every(p=>(r+z)%p))),Q=P.filter(p=>p>7);
const output=[];
for(const r of R){
 const a=Q.map(p=>Uint8Array.from({length:p},(_,t)=>+off.every(z=>(r+210*t+z)%p)));
 let h=1,v=[0];for(let i=0;i<4;i++){const p=Q[i],w=[];for(const s of v)for(let t=s;t<h*p;t+=h)if(a[i][t%p])w.push(t);h*=p;v=w;}
 let screened=0,tuple=0,closest=null;const exact=[];
 for(const s of v)for(let t=s;t<=Math.floor((B-H-r)/210);t+=h){
  const n=210*t+r;if(n<=67)continue;let j=4;for(;j<Q.length&&a[j][t%Q[j]];j++);
  if(j!==Q.length)continue;screened++;if(!off.every(x=>prime(n+x))||!off.every(x=>trial(n+x)))continue;tuple++;
  let extra=0;for(let x=2;x<H;x+=2)if(!off.includes(x)&&prime(n+x)&&trial(n+x))extra++;
  if(extra===0)exact.push(n);if(closest===null||extra<closest[0])closest=[extra,n];
 }
 output.push([r,screened,tuple,closest,exact]);
}
const z=[];for(let x=3;x<=429;x+=2)if(trial(x))z.push(x);const small=[];
for(let i=0;i+7<z.length&&z[i]<=67;i++)if(off.every((x,j)=>z[i+j]===z[i]+x))small.push(z[i]);
return {off,output,small};}
const a=[0,12,48,96,218,290,350,362];console.log(check(a),check(a.map(x=>362-x).reverse()));
```

The linked gate capped at 122 addresses just this induced guard shape, not all larger-gap prime blocks, the fold-40 tape, or the leading Gilbreath wall.
