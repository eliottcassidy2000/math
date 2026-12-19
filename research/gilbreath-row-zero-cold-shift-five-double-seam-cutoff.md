# A double seam gives a cap-free cutoff at shift five

The [single-seam cutoff at shift four](gilbreath-row-zero-cold-shift-four-all-depth-cutoff.md) extends one spatial step, but a single seam at shift five loses too much. **In a consecutive odd-prime block, two columns five primes apart that are both binary at row zero cannot first become hot together at depth six or later.** No cap and no exception budget on the prime gaps are assumed.

## The wider state

For a possible first depth r≥6, track eleven entries, columns 0,…,10, so both marked columns 0 and 5 retain their entire five-step cones. In every inspected row at times t≤r−6, the left and right boundaries are both binary through five differences. Within each six-entry cone, the entry j steps to the right of its anchor is at most 2^j. This follows inductively from
```
(D^d x)_j ≤ (D^d x)_(j−1) + (D^(d+1) x)_(j−1)
```
and the bound 1 on the left boundary. Where the two cones overlap (column 5), the stricter bound 1 applies.

Create all positive top states meeting the binary requirements and the 3–5–7–11 wheel, except handle tiny starts separately. For starts above 11 exactly **466** such states exist. A transition uses the ten differences and appends one value, from 0 to 32, for the still unobserved exterior. This range is complete during the required cold history. At the putative final transition the appended value need not be bounded: to *exclude* a hit, test only whether the first mark could be hot after the next five differences and whether the second mark remains binary through the four differences before that. The latter both checks the earlier required cold rows and uses no unobserved entry. This is a necessary test, so it may overcount.

None of the 466 states passes the necessary test for depth six, and **none has any successor** for longer delays. At starts 5,7,11 one of the two marks is already hot by depth one. The start 3 has the actual initial state (1,1,2,1,2,1,2,3,1,3,2), which can be inserted even though it fails the wheel. The resulting finite state search repeats with no passing terminal test; the final subset has 186,848 states. Thus no case is left out.

## Sharp shorter spans and actual blocks

At shift five the exact minimum actual span at depth 3 is **48**; both minimizing words occur at starts 3,919,211 and 9,600,551. At depth 4 it is **56**, realized at start 17,945,346,437 by half-gaps (1,2,3,1,8,1,2,4,5,1). Trial division checks all sites, including interlopers. At depth 5 the minimum **admissible** span is 62, with unique word (1,2,3,4,5,1,2,3,4,5,1) and equal first hot heights 3. I do not assert an actual prime realization at depth five. This distinguishes a cap-free exclusion from a sharp prime existence statement.

## Replays

```js
function seam(s){
const D=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i])),k=a=>a.join(',');
const prime=[3,5,7,11,13].filter(p=>p<=2*s+2);
const starts=new Map();
function extend(a,z,old){
 const first=a.length-s; if(first<0)return true;let c=a.slice(s);
 while(c.length>1)c=D(c);
 return c[0]<=1;
}
function top(a,rs,w){const j=a.length;if(j===2*s+1){starts.set(k(a),a);return;}
 const pos=j%s;
 for(let x=1;x<=2**(j===2*s?s:pos);x++){
  const v=w+x, rr=rs.map((b,i)=>b|1<<(v%prime[i]));
  if(rr.some((b,i)=>b===(1<<prime[i])-1))continue;
  a.push(x);let q=a.slice(j>=s?s:0);while(q.length>1)q=D(q);
  let L=j===s?a.slice():[0];while(L.length>1)L=D(L);if(q[0]<=1&&L[0]<=1)top(a,rr,v);a.pop();
 }
}
top([],prime.map(()=>1),0); if(s===5){const w=[1,1,2,1,2,1,2,3,1,3,2];starts.set(k(w),w);}let cur=starts,seen=new Set,out=[];
for(let d=0;d<300;d++){
 if(cur.size>300000){out.push(["large",cur.size]);break;}let sig=[...cur.keys()].sort().join(';');if(seen.has(sig)){out.push(["cycle",d]);break;}seen.add(sig);
 let pass=0,next=new Map();for(const a of cur.values()){
  const b=D(a);if(b[0]>1||b[s]>1)continue;
  let l=b.slice(0,s+1);while(l.length>1)l=D(l);
  // All trailing partial differences (through order s-1) must stay binary.
  let u=b.slice(s),good=true;while(u.length){if(u[0]>1){good=false;break;}u=D(u);}
  if(!good)continue;
  if(l[0]>1){pass++;continue;}
  for(let x=0;x<=2**s;x++){const w=[...b,x];let y=w.slice(s);while(y.length>1)y=D(y);if(y[0]<=1)next.set(k(w),w);}
 }
 out.push([d,cur.size,pass]);cur=next;
}
return {s,out};
}
const cert=seam(5).out;
if(cert.some(row=>row[2]!==0&&row[0]!=="cycle")||String(cert.at(-1))!=="cycle,12")
 throw Error("double-seam replay");
function minspan(r,B,C,K,exact=false,sites=[0,3]){
 const q=[3,5,7,11,13,17,19].filter(p=>p<=r+sites.at(-1)+2),L=r+sites.at(-1)+1,T=[],a=[];
 let m=B+1,ans=[],states=0;
 function dfs(s,bits,nlong,e,hits){
  states++;const j=a.length;if(j===L){if(s<m){m=s;ans=[];}if(s===m)ans.push([a.slice(),hits]);return;}
  for(let x=1;x<=C&&s+x+L-j-1<=Math.min(m,B);x++){
   if(nlong+(x>4)>K||sites.includes(j)&&x!==1)continue;
   const u=s+x,b=bits.map((v,k)=>v|1<<(u%q[k]));
   if(b.some((v,k)=>v===(1<<q[k])-1))continue;
   const f=e.slice(),H=hits.slice();let ok=true;
   for(let k=0;k<sites.length;k++){let z=j-sites[k];if(z<0||z>r)continue;
    let b0=x;const a0=e[k],a1=[];
    for(const y of a0){a1.push(b0);b0=Math.abs(y-b0);}a1.push(b0);f[k]=a1;
    if(z>0&&z<r&&b0>1){ok=false;break;}
    if(z===r){if(b0<2||(exact&&k>0&&b0!==H[0])){ok=false;break;}H[k]=b0;}
   }
   if(!ok)continue;a.push(x);dfs(u,b,nlong+ +(x>4),f,H);a.pop();
  }
 }
 dfs(0,q.map(()=>1),0,sites.map(()=>[]),[]);
 return {r,B,C,K,exact,sites,min:ans.length?2*m:null,ans,states};
}
function least(n){for(let i=2;i*i<=n;i++)if(n%i===0)return i;return n;}
const examples=[
 [3,48,3919211,[1,2,1,5,6,1,2,1,5]],
 [3,48,9600551,[1,2,1,6,5,1,2,1,5]],
 [4,56,17945346437,[1,2,3,1,8,1,2,4,5,1]]
];
for(const [r,S,x,w] of examples){
 const z=minspan(r,S/2,S/2,99,false,[0,5]);if(z.min!==S||!z.ans.some(([v])=>String(v)===String(w)))throw Error("span");
 let O=[0];for(const h of w)O.push(O.at(-1)+2*h);
 for(let j=0;j<=S;j++)if((least(x+j)===x+j)!==O.includes(j))throw Error("prime block");
}
const t=minspan(5,31,31,99,false,[0,5]);if(t.min!==62||t.ans.length!==1)throw Error("depth-five minimum");
```
