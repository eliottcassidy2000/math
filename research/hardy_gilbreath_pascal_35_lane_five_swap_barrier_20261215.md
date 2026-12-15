# No legal five-lane replacement from the quartic island

At the fixed mask 40 and consecutive-prime fixture ending at 84,047, there are **zero legal exact-five replacements** from the 18 known optimal banks. Combined with the [exact-four census](https://github.com/eliottcassidy2000/math/blob/41fd039578ba444329ed34bb391459aef1a33003/research/gilbreath_pascal_35_lane_four_swap_barrier_20261215.md), an exit preserving the fixed plane and 35-driver guarantee needs at least six replacements. Six is not claimed sufficient. This is a finite exchange theorem, not a Gilbreath wall bound.

Enumerate every five-set of removed lanes; the [meet-witness cover](https://github.com/eliottcassidy2000/math/blob/5b1c6b91aeaeed91f72ff37608825a0c008888f7/research/gilbreath_pascal_four_swap_topology_and_five_swap_core_gate_20261215.md) leaves 138,664 survivor sets over the 18 banks, independently verified by a two-word bitmask replay. The fresh-lane decoder inserts lanes in increasing order and checks their final downset parity and nontrivial meets on insertion. The new pruning is on **survivor parity**. Before inserting a fresh lane x, every survivor y<x has already received all its possible fresh incidences: no future candidate ≥x can be a subset of y. A parity mismatch there rejects both x and the entire larger candidate range at that node. Complete states must pass all survivor equations. The search reaches zero complete legal five-swaps.

```js
const C=[40,41,42,56,57,58,104,106,120,122,168,170,184,185,186,248,249,250,251,252,253,254,255,504,505,506,507,508,509,510,511];
const T=[[296,312,313],[296,297,312],[296,297,360],[296,297,440],[296,440,441],[424,440,441]];
const B=[43,59,187].flatMap(r=>T.map(t=>[...C,r,...t].sort((a,b)=>a-b)));
const D=Array.from({length:512},(_,x)=>x).filter(x=>(x&40)===40), sub=(a,b)=>(a&b)===a;
const P=[],s=new Uint8Array(110000);
for(let x=2;P.length<8195;x++)if(!s[x]){P.push(x);for(let j=x*x;j<s.length;j+=x)s[j]=1;}
if(P[8192]!==84047)throw Error("prime fixture");
const obs=Array(512);
for(const x of D){let v=0;for(let j=0;j<16;j++)v^=((P[8192-512*j-x]-1)>>1)&1;obs[x]=v;}

const banks=new Set(B.map(a=>a.join())), all=[],escapes=[];let eligible=0,valid=0,passes=0;
for(const A of B){
 const S=new Set(A),R=D.filter(x=>!S.has(x)), own=new Map(A.map((x,i)=>[x,i]));
 const wt=Array.from({length:35},()=>[]), pc=Array.from({length:512},(_,x)=>A.reduce((z,y,i)=>sub(x,y)?[z[0]^(i<32?1<<i:0),z[1]^(i>=32?1<<(i-32):0)]:z,[0,0]));
 for(let i=0;i<35;i++)for(let j=i+1;j<35;j++){const k=own.get(A[i]&A[j]);if(k!==i&&k!==j)wt[k].push([i,j]);}
 let e0=eligible,v0=valid;
 for(let i=0;i<35;i++)for(let j=i+1;j<35;j++)for(let k=j+1;k<35;k++)for(let l=k+1;l<35;l++)for(let m=l+1;m<35;m++){
  const drop=[i,j,k,l,m],dr=new Set(drop);if(drop.some(n=>wt[n].some(([a,b])=>!dr.has(a)&&!dr.has(b))))continue;eligible++;
  const K=A.filter((_,n)=>!dr.has(n)),KS=new Set(K);
  let dl=0,dh=0,tl=0,th=0;for(let index of drop){if(index<32)dl|=1<<index;else dh|=1<<(index-32);tl^=pc[A[index]][0];th^=pc[A[index]][1]}
  tl&=~dl;th&=~dh;
  const F=[], present=new Uint8Array(512);K.forEach(x=>present[x]=1);
  for(const x of R){
   let req=new Set(),p=1,flag=true;
   for(const y of K){if(sub(y,x))p^=1;let z=x&y;if(z===x||KS.has(z))continue;if(S.has(z)){flag=false;break;}req.add(z);if(req.size>4){flag=false;break;}}
   if(flag){let u=0,v=0;for(let y=0;y<35&&A[y]<x;y++){if(y<32)u|=1<<y;else v|=1<<(y-32);}F.push([x,[...req],p,pc[x][0]&~dl,pc[x][1]&~dh,u&~dl,v&~dh]);}
  }
  let chosen=[];
  function add(s,a,b){
   let rem=5-chosen.length;
   if(!rem){passes++;if(a!==tl||b!==th)return;
    valid++;let Z=[...K,...chosen].sort((a,b)=>a-b);
    if(!banks.has(Z.join()))escapes.push([A,drop.map(j=>A[j]),chosen.slice()]);return;}
   outer: for(let h=s;h<=F.length-rem;h++){
    const [x,req,p0,pl,ph,u,v]=F[h];if(((a^tl)&u)||((b^th)&v))break;if(rem===1&&((a^pl)!==tl||(b^ph)!==th))continue;
    for(let z of req)if(!present[z])continue outer;
    let p=p0;
    for(let y of chosen){let z=x&y;if(!present[z])continue outer;if(z===y)p^=1;}
    if(p!==obs[x])continue;
    present[x]=1;chosen.push(x);add(h+1,a^pl,b^ph);chosen.pop();present[x]=0;
   }
  }
  add(0,0,0);
 }
 all.push([eligible-e0,valid-v0]);text({bank:all.length-1,eligible:eligible-e0,valid:valid-v0,example:escapes[0]});
}
text({eligible,passes,valid,escapes:escapes.length,example:escapes[0],all});
if(eligible!==138664||passes!==0||valid!==0||escapes.length)throw Error("unexpected census");
```
