# With five Gilbreath color rows, exactly 1,069 cuts support one threshold

[Hadamard's depth-90 reset](https://github.com/eliottcassidy2000/math/blob/d48e93ffff85f05cb4b08e2d9b6865024d04b280/research/hadamard-gilbreath-five-row-exact-reset-90.md) gives a five-row finite certificate with a comparison at cut 45. Its exact upper-threshold address set through all 8,192 cuts is

    {45,46,…,1114} minus {204}.

Thus there are **1,069** successful sites. The first and last endpoints are primes 211 and 8971. At the lone interior hole, cut 204, a bad full tape reaches the true mark 1277. At every successful cut from 91 onward the smallest bad endpoint is exactly 16 above its true mark. This shifts the last usable address earlier than 1790 in the [six- and seven-row maps](https://github.com/eliottcassidy2000/math/blob/d8f19a9f7f5a96c2233501f91c169e01221ac2f7/research/hadamard-gilbreath-all-8192-upper-threshold-sites.md) despite eliminating four of their five internal holes by shortening the usable window.

## Exact transport and early threshold

Keep the entire integer diagonal and a historical wall-failure flag through append 91. Thereafter the off-wall reset theorem says a complete tape with a clean wall at that stage is binary, so a bad tape is exactly one with the historical flag set. At that cut project bad histories onto the six low slots. For each low state retain the minimum running sum. Future measured colors use only those slots, so a smaller sum on the same state dominates for *all* later upper comparisons, and any admissible shallow suffix can lift through the same deep history.

The forward six-slot min-plus scan computes the cheapest bad prefix ending at each state at every late cut. A backward scan from append 8192 tests which such states truly have a full suffix under the five colors. Taking the minimum only over suffix-supported states avoids mistaking a short-prefix artifact for a bad tape. Store the shallow tuples in base 64 and recompute transitions in the backward sweep; no early or late primality tests are needed. The final smallest bad mark is 752 below the measured mark, so no possible upper threshold there can eliminate it while admitting the real panel.

The first 91 actual source gaps are all their least positive representatives modulo 8. Hence a permissive true upper threshold at any early cut j≤91 fixes precisely the first j sources to their measured representatives. These early tests are nested. Start the deep scan at that fixed diagonal, retain the bad flag and test for a match in the suffix-supported six-slot set at 91. At j=44 there are 38 reachable bad states with a full suffix; at j=45 there are none. This proves the exact early boundary without repeating all 90 tests.

All conclusions concern this finite input model with measured source residues, positivity, cap 36 and measured off-wall mod-8 colors through row five. They do not assert the same classification for exact endpoint equality at all late cuts, or prove the infinite conjecture.

## Standalone replay

~~~js
const text=x=>console.log(JSON.stringify(x)),store=()=>{};

function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=100, actual=primePanel();
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};


const H=5,cut=91,lim=Array.from({length:H+1},(_,i)=>64**i),colors=[[]],pref=[0];
for(let i=1;i<=N;i++){colors.push(step(colors[i-1],actual[i-1]).slice(0,H+1));pref.push(pref.at(-1)+actual[i-1]);}
const trueD=[[]];for(let i=1;i<=cut;i++)trueD.push(step(trueD[i-1],actual[i-1]));
const ch=a=>String.fromCharCode(...a), pack=a=>a.slice(0,H+1).reduce((s,x,j)=>s+x*lim[j],0);
function arcs(a,n,out){
 const c=colors[n];
 src:for(let u=(c[0]&7)||8;u<=36;u+=8){
  let k=u,v=u;
  for(let j=1;j<=H;j++){
   v=Math.abs(v-Math.floor(a/lim[j-1])%64);
   if((v^c[j])&7)continue src;
   k+=v*lim[j];
  }
  out(k,u);
 }
}
function early(j,back=null){
 let P=new Map([[ch(trueD[j])+(trueD.slice(1,j+1).some(d=>d.at(-1)>1)?"!":""),0]]),peak=1;
 for(let n=j+1;n<=cut;n++){
  const Q=new Map(),a=colors[n];
  for(const [k,c] of P)src:for(let u=(a[0]&7)||8;u<=36;u+=8){
   const f=[u];for(let h=1;h<n;h++){
    const v=Math.abs(f[h-1]-k.charCodeAt(h-1));f.push(v);
    if(h<=H&&h<n-1&&((v^a[h])&7))continue src;
   }
   const b=k.length>n-1||f.at(-1)>1;
   if(n===cut&&!b)continue;
   const r=n===cut?pack(f):ch(f)+(b?"!":"");
   if(n===cut&&back&&!back.has(r))continue;
   const cost=j?0:c+u;if(!Q.has(r)||Q.get(r)>cost)Q.set(r,cost);
  }
  P=Q;peak=Math.max(peak,Q.size);
 }
 return {P,peak};
}
let {P,peak}=early(0), high=P.size, cache=[];
const snap=(n,Q)=>cache[n]=[Float64Array.from(Q.keys()),Int32Array.from(Q.values())];
snap(cut,P);
for(let n=cut+1;n<=N;n++){
 const R=new Map();for(const [a,c] of P)arcs(a,n,(b,u)=>{if(!R.has(b)||R.get(b)>c+u)R.set(b,c+u);});
 snap(n,R);P=R;high=Math.max(high,R.size);
}
let back=new Set(P.keys()),marks=new Int32Array(N+1);
for(let n=N;n>=cut;n--){
 const [X,C]=cache[n];let best=Infinity;
 for(let k=0;k<X.length;k++)if(back.has(X[k]))best=Math.min(best,C[k]);
 if(best===Infinity)throw Error("no bad tape");
 marks[n]=2*(best-pref[n]);if(n===cut)break;
 const prev=new Set();for(const a of cache[n-1][0])arcs(a,n,b=>{if(back.has(b))prev.add(a);});
 back=prev;
}
let last=marks.findLastIndex(x=>x>0),holes=[];
for(let i=cut;i<=last;i++)if(marks[i]<=0)holes.push([i,marks[i]]);
if(actual.slice(0,cut).some(x=>x!==((x&7)||8)))throw Error("early monotonicity");
text({last,holes,end:marks[N],peak,high,modes:[...new Set(marks.slice(cut,last+1))]});
let l=0,r=45;
if(early(r,back).P.size)throw Error("cut45 does not suffice");
while(r-l>1){const m=(l+r)>>1,{P}=early(m,back);text([m,P.size]);if(P.size)l=m;else r=m;}
const summary={first:r,last,holes,count:last-r+1-holes.length,end:marks[N],peak,high,lateFirst:marks[cut]};
store("fiveThreshResult",summary);text(summary);

if(String([summary.first,summary.last,summary.count,summary.end])!=="45,1114,1069,-752"||
   JSON.stringify(summary.holes)!=="[[204,0]]"||
   ![...marks.slice(91,1115)].every((x,i)=>x===(i+91===204?0:16)))throw Error("wrong map");
~~~

Archive connections: [same-mark splice](https://github.com/eliottcassidy2000/math/blob/f3d288b49f316e845fa9eac72e0d8236f05885cd/research/hadamard-gilbreath-exact-anchor-same-threshold-frontier.md) distinguishes a real late collision from a lower bound; [marked source bridge](https://github.com/eliottcassidy2000/math/blob/002fabd78610fec5e7a7e48458506d28a7e81891/research/collatz-winning-pair-exact-dyadic-rung-fibers.md) requires the same finite named state on both sides of a cut; [the 27-site causal certificate](https://github.com/eliottcassidy2000/math/blob/8e1caf0cc429f069b911c2134643feba2cad4575/research/gilbreath-wall-only-27-exceptions-sharp.md) contrasts preserving the wall with preserving a full reset. Here the deep flag is settled before the shallow transport begins.
