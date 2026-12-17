# Full-series width-13 hulls 804 and 860 excluded through starts of 8×10^15

In the [exact singular-series ranking](https://github.com/eliottcassidy2000/math/blob/02b4483aaf885dec35838797b16e4d4b146d2e18/research/gilbreath-modular-alias-hulls-exact-singular-series-and-extra-site-ranking.md), hull 860 is the leading width-13 full mod-5 placement through hull 900; hull 804 ranks third. Neither was in the [existing nine Pareto-hull sweep](https://github.com/eliottcassidy2000/math/blob/e72219661c17f9a35b8b79341df77ebb15b507fe/research/gilbreath-all-nine-pareto-hulls-excluded-to-10e15.md). This independent finite sweep checks both up to **8,000,000,000,000,000** inclusive as a start bound.

Both placements use loop variable 61 and separation 510, B first. The tails are 55 and 27 in order of decreasing hull.

| Hull | Legal phases mod 31# | Starts in wheel classes through the bound | Through-997 small-prime survivors | Pass all wanted-site tests |
|---:|---:|---:|---:|---:|
| 860 | 10400 | 414837461 | 3 | 0 |
| 804 | 8800 | 351016310 | 2 | 0 |

Trial division checks starts up to 1000 separately, so a wanted site equal to a sieve prime is never treated as composite. For larger starts, CRT enumerates every legal phase modulo 31# and the prime table rejects a start when a required offset hits zero. The remaining five starts each fail a strong base-2 test among the first three required sites. This test is used only to reject, not to certify any surviving site prime. All addresses and their increments are below 2^53, and strong tests use exact BigInt modular multiplication. No interior check is needed. This does not exclude other hulls or starts beyond the cutoff.

```js
const assert=(x)=>{if(!x)throw Error("certificate")};
const eq=(a,b)=>assert(JSON.stringify(a)===JSON.stringify(b));
const P=[2,3,5,7,11,13,17,19,23,29,31];
const off=a=>a.reduce((v,x)=>[...v,v.at(-1)+2*x],[0]);
const wheel=(a,p)=>new Set(a.map(x=>x%p)).size<p;
function depth(w){for(let d=0;w.length;d++){if(w[0]!==1)return d;
 w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));}return null;}
const record=(w,k)=>JSON.stringify([w.slice(0,k),w.slice(-k),
 Array.from({length:w.length-k+1},(_,i)=>w.slice(i,i+k).join(",")).sort()]);
const four=(y,z)=>[[1,2,4,8,16,2,4,8,y,2,4,8,z],[1,2,4,8,y,2,4,8,16,2,4,8,z]];
const five=(y,z)=>[[1,2,4,8,16,y,4,8,16,2,4,8,16,2,z],[1,2,4,8,16,2,4,8,16,y,4,8,16,2,z]];
function census(k,H){
 const f=k===4?four:five, C=k===4?118:182, out=[];
 for(let y=k===4?31:17;C+2*(y+1)+2<=H;y+=15)
 for(let z=1;C+2*(y+z)+2<=H;z++){
  const [a,b]=f(y,z);if(depth(a)===depth(b))continue;
  const [A,B]=[off(a),off(b)], L=A.at(-1);
  assert(L===C+2*(y+z)&&L===B.at(-1));
  if(!P.every(p=>wheel(A,p)&&wheel(B,p)))continue;
  for(const rev of [false,true]) {
   const [X,Y]=rev?[B,A]:[A,B];
   for(let h=2;h+L<=H;h+=2){
    const Z=Y.map(x=>x+h);
    if(h<=L&&(X.some(x=>x>=h&&!Z.includes(x))||Z.some(x=>x<=L&&!X.includes(x))))continue;
    if(P.every(p=>wheel([...X,...Z],p)))out.push([y,z,rev,h,L,depth(a),depth(b)]);
   }
  }
 }return out;
}

const psearch=n=>{if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;};

const cap=8*10**15;
function strong2(x){const n=BigInt(x);let d=n-1n,k=0;while(!(d&1n)){d>>=1n;k++;}
 let a=2n,v=1n;while(d){if(d&1n)v=v*a%n;d>>=1n;a=a*a%n;}
 if(v===1n||v===n-1n)return true;while(--k>0){v=v*v%n;if(v===n-1n)return true;}return false;}
function run(z){
 const [a,b]=four(61,z),T=off(b).concat(off(a).map(x=>x+510)),ps=Array.from({length:1000},(_,p)=>p).filter(psearch),bound=T.at(-1),veto=[];
 let M=1, R=[0];
 for(const p of ps){let mask=new Uint8Array(p);for(const x of T)mask[(p-x%p)%p]=1;if(p<=31){let next=[];for(let r of R)for(let j=0;j<p;j++)if(!mask[(r+j*M)%p])next.push(r+j*M);R=next;M*=p;}else veto.push([p,mask]);}
 if(!Number.isSafeInteger(cap+M+bound))throw Error("wide address");
 let nphase=R.length,count=[0,0],surv=[0,0],tests=Array(T.length).fill(0),examples=[],small=[],last=0,largest=0;
 for(let x=2;x<=1000;x++)if(T.every(d=>psearch(x+d)))small.push(x);
 veto.sort((a,b)=>b[1].reduce((s,v)=>s+v,0)/b[0]-a[1].reduce((s,v)=>s+v,0)/a[0]);
 const a0=veto[0],a1=veto[1],a2=veto[2];
 for(const r of R){
  const N=Math.floor((cap-r)/M)+1;count[1]+=N;count[0]+=Math.floor((1e15-r)/M)+1;
  let x=r;if(x<=1000)x+=M;
  for(;x<=cap;x+=M){
   if(a0[1][x%a0[0]]||a1[1][x%a1[0]]||a2[1][x%a2[0]])continue;
   let ok=true;for(let j=3;j<veto.length;j++){const v=veto[j];if(v[1][x%v[0]]){ok=false;last=Math.max(j,last);largest=Math.max(largest,v[0]);break;}}
   if(!ok)continue;
   surv[1]++;if(x<=1e15)surv[0]++;
   let j=0;for(;j<T.length;j++){tests[j]++;if(!strong2(x+T[j]))break;}if(j===T.length)examples.push(x);
  }
 }
 return {z,bound,nphase,M,count,surv,tests,examples,small,lastProbePrime:veto[last][0],largest};
}
const actual=[run(55),run(27)];
if(JSON.stringify(actual)!=="[{\"z\":55,\"bound\":860,\"nphase\":10400,\"M\":200560490130,\"count\":[51854678,414837461],\"surv\":[0,3],\"tests\":[3,2,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],\"examples\":[],\"small\":[],\"lastProbePrime\":997,\"largest\":997},{\"z\":27,\"bound\":804,\"nphase\":8800,\"M\":200560490130,\"count\":[43877045,351016310],\"surv\":[0,2],\"tests\":[2,2,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0],\"examples\":[],\"small\":[],\"lastProbePrime\":857,\"largest\":857}]")throw Error("different census");
console.log(actual);
```
