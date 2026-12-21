# Ten residual panels: sharp tradeoff between anchor count and largest read prime

Start with [Euclid's 90 unanchored certificates and ten admissible failures](https://github.com/eliottcassidy2000/math/blob/808af3979718b1eb583aa95e26d0a113aea677f3/research/euclid-gilbreath-hundred-panels-unanchored-wheel-admissibility.md). The ten remaining panels are the same as in [Euclid's ten-anchor certificate](https://github.com/eliottcassidy2000/math/blob/dab61436280407a9136c53fb773e9015c313f9db/research/euclid-gilbreath-ten-anchors-close-unanchored-wheel.md). Here the new constraint is a ceiling on the **prime used in each anchor report**, not on the gratis unanchored admissibility wheel. Count distinct named (site, prime) reports, with the actual residue supplied at that site. Use all finite unanchored prime-wheel constraints, and test each panel locally, sharing a report at a named site when it belongs to more than one panel.

| Largest allowed read prime | Exact minimum added reports across ten panels |
|---|---:|
| 3 through 13 | 12 |
| 17 through 29 | 11 |
| 31 through 97 | 10 |

In particular 31 rather than 47 suffices at 10 reports, and 31 is the first ceiling where that count is possible. A ceiling of 17 is the first where 11 suffice. There are no claims about a ceiling beyond 97 or about an unknown actual transcript.

### Fixed bank and overlap proof

Eight panels are pairwise disjoint and disjoint from the remaining overlap. Each admits a wrong apex with no read, so it costs at least one report. One report mod 3 suffices on each, at the sites

    185543, 360803, 407359, 790277, 1053617, 1240271, 1301957, 1446703.

The two panels ending at 435817 and 435859 have 30 and 116 wrong-apex admissible tapes. With ceiling 31 the unique two-report bank is

    (435679,19), (435733,31).

With ceiling 17 a three-report bank is (435679,3), (435763,3), (435733,17). The counts of three-report banks through ceilings 13,17,19,23,29 are respectively 0,36,145,200,200. With only mod 3 use (435679,3), (435731,3), (435733,3), (435763,3).

For a candidate tape with offsets z_i, a report (site j, prime p) forces the starting phase to be actual_label_j−z_j mod p. This rules it out if any offset lands on zero. Two reports modulo the same prime can also force inconsistent phases; the replay includes that case, rather than treating reported constraints as independent vetoes. Different primes are independent by CRT. For any bank to exclude a named candidate in these conditions, either one report's translated tape has a zero, or two same-prime reports clash. Thus bitwise OR of single and pair rejection masks is exact, not a heuristic. Exhaustion of all one-report banks through 97 and all two- and three-report banks through 31 gives the table. The finite counts concern the model of admissible raw bands; no alternate tape is asserted to consist of consecutive primes. This read-versus-wheel tradeoff does not prove Gilbreath.

## Exact replay

```js
const N=2000000,ds=[10,30,60,100,122,150],T=6,B=2*T+2;
const comp=new Uint8Array(N+1);for(let i=2;i*i<=N;i++)if(!comp[i])for(let j=i*i;j<=N;j+=i)comp[j]=1;
const primes=[];for(let p=3;p<=N;p+=2)if(!comp[p])primes.push(p);
const D=new Uint16Array(151),ring=ds.map(()=>new Uint8Array(B)),out=[];
for(let t=1;t<primes.length;t++){
 let x=(primes[t]-primes[t-1])/2;
 for(let j=0;j<=Math.min(t-1,150);j++){let q=D[j];D[j]=x;x=Math.abs(x-q);}
 for(let j=0;j<ds.length;j++){
  let d=ds[j],b=ring[j];b[t%B]=D[d];if(t-B<d)continue;
  let y=Array.from({length:B},(_,i)=>b[(t-B+1+i)%B]), M=Math.max(...y);
  if(M<2||M>3||y.some((x,i)=>!(i%2)&&x>1))continue;
  let z=y.filter((x,i)=>!(i%2)),a=y.filter((x,i)=>i%2).map(x=>(1<<(x%2))|(x%2+2<=M?1<<(x%2+2):0)), cost=a.map(()=>0),ladder=false;
  while(a.length>1){
   let g=z.slice(1);if(g.length>=3&&(g.length%2)&&g.every((x,i)=>x===(1^(i%2))))ladder=true;
   const c=[];for(let i=0;i<g.length;i++){let v=0;for(let x=0;x<=M;x++)for(let y=0;y<=M;y++)if((a[i]>>x&1)&&(a[i+1]>>y&1))v|=1<<Math.abs(Math.abs(x-g[i])-Math.abs(y-g[i]));c.push(v);}
   cost=g.map((x,i)=>Math.min(cost[i],cost[i+1])+x);a=c;z=g.map((x,i)=>x^z[i]);
  }
  if(cost[0]>M-2||ladder||!(a[0]>>(2+z[0])))continue;
  const C=primes.slice(t-B-d,t+1);
  out.push([d,primes[t],C]);
 }
}

function fold(a){
  for(let n=a.length-1;n>0;n--)for(let j=0;j<n;j++)a[j]=Math.abs(a[j]-a[j+1]);
  return a[0];
}

const unresolved=[];
for(const [d,p,C] of out){
 const raw=C.slice(1).map((v,j)=>(v-C[j])/2),target=fold(raw.slice());
 const b=raw.map(x=>{let l=1+4*Math.floor((x-1)/4);return l+ +(l%2!==x%2)});
 const n=b.length,ps=[],seen=new Set(),path=[],z=[0],bad=[];
 for(let p=7;p<=n+1;p++){
  let ok=true;for(let q=2;q*q<=p;q++)if(p%q===0)ok=false;
  if(ok)ps.push(p);
 }
 function go(i,r,key){
  if(i===n){
   if(seen.has(key))return;seen.add(key);
   if(ps.some(p=>new Set(z.map(x=>x%p)).size===p))return;
   if(fold(path.slice())!==target)bad.push(z.slice());
   return;
  }
  for(let w=b[i];w<=b[i]+2;w+=2){
   let q=(r+2*w)%15;if(q%3&&q%5){path[i]=w;z[i+1]=z[i]+2*w;go(i+1,q,key*2n+BigInt(w!==b[i]));}
  }
 }
 for(const r of [1,2,4,7,8,11,13,14])go(0,r,0n);
 if(bad.length)unresolved.push({p,d,C,target,bad});
}

const split=unresolved.filter(x=>x.p===435817||x.p===435859);
const rest=unresolved.filter(x=>!split.includes(x));
if(rest.length!==8||split.map(x=>x.bad.length).join()!=='30,116')throw Error('fixture');
for(let i=0;i<unresolved.length;i++)for(let j=i+1;j<unresolved.length;j++){
 const a=unresolved[i],b=unresolved[j];
 if(a.C.some(x=>b.C.includes(x))!== (split.includes(a)&&split.includes(b)))throw Error('overlap');
}
const expected3=[185543,360803,407359,790277,1053617,1240271,1301957,1446703];
if(rest.map(({C,bad})=>C.find((x,j)=>bad.every(z=>z.some(v=>(x+v-z[j])%3===0)))).join()!==expected3.join())
 throw Error('eight disjoint panels');
const rivals=split.flatMap(({C,bad})=>bad.map(z=>({C,z})));
const sites=[...new Set(rivals.flatMap(x=>x.C))].sort((a,b)=>a-b);
const full=(1n<<BigInt(rivals.length))-1n;
const primes31=[3,5,7,11,13,17,19,23,29,31];
function reads(Q){
 const U=[];
 for(const q of Q)for(const x of sites){
  const phases=[];let mask=0n;
  for(let i=0;i<rivals.length;i++){
   const {C,z}=rivals[i],j=C.indexOf(x);
   if(j<0){phases.push(-1);continue;}
   const p=((x-z[j])%q+q)%q;phases.push(p);
   if(z.some(v=>(p+v)%q===0))mask|=1n<<BigInt(i);
  }
  U.push({x,q,phases,mask});
 }
 return U;
}
const U=reads(primes31);
if(reads([...primes31,37,41,43,47,53,59,61,67,71,73,79,83,89,97]).some(a=>a.mask===full))
 throw Error('single report');
const joint=U.map((a,i)=>U.slice(i+1).map(b=>{
 let m=a.mask|b.mask;
 if(a.q===b.q)for(let k=0;k<rivals.length;k++)
   if(a.phases[k]>=0&&b.phases[k]>=0&&a.phases[k]!==b.phases[k])m|=1n<<BigInt(k);
 return m;
}));
const J=(i,j)=>joint[Math.min(i,j)][Math.abs(i-j)-1];
const endpoint=i=>[U[i].x,U[i].q].join('/');
let two=[],three=Array(primes31.length).fill(0);
for(let k=0;k<U.length;k++)for(let j=0;j<k;j++){
 if(J(j,k)===full)two.push([endpoint(j),endpoint(k)].join(','));
 for(let i=0;i<j;i++)if((J(i,j)|J(i,k)|J(j,k))===full)three[Math.floor(k/sites.length)]++;
}
if(two.join(';')!=='435679/19,435733/31')throw Error('two-read bank');
const P3=three.map((_,i)=>three.slice(0,i+1).reduce((sum,x)=>sum+x,0));
if(P3.join()!=='0,0,0,0,0,36,145,200,200,1504')throw Error('three-read count');
const works=labels=>{
 const v=labels.map(s=>U.findIndex((_,i)=>endpoint(i)===s));
 let m=0n;for(let j=0;j<v.length;j++)for(let i=0;i<j;i++)m|=J(v[i],v[j]);return m===full;
};
if(!works(['435679/3','435731/3','435733/3','435763/3'])||
 !works(['435679/3','435763/3','435733/17']))throw Error('attainment');

```
