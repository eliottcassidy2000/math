# Six replacements escape the Pascal quartic island and admit a cubic

The [complete five-swap barrier](https://github.com/eliottcassidy2000/math/blob/ed63de3f9c7eb3feb1e2fae6a4ed83332de5a6c3/research/hardy_gilbreath_pascal_35_lane_five_swap_barrier_20261215.md), together with the earlier one-through-four census, is sharp: **exactly six simultaneous replacements are enough to leave the 18-bank island**, with its fixed mask 40, 35 drivers, and the same prime fixture at 84,047. In fact the new bank can be matched by a cubic. This is a finite marked-bank result, not a claim about the full 128-address word, actual-prime edits, or the Gilbreath wall.

## Certificate

```text
source: 40, 41, 42, 43, 56, 57, 58, 104, 106, 120, 122, 168, 170, 184, 185, 186, 248, 249, 250, 251, 252, 253, 254, 255, 424, 440, 441, 504, 505, 506, 507, 508, 509, 510, 511
drop:   252, 253, 254, 255, 506, 507
add:    172, 428, 430, 444, 445, 446
target: 40, 41, 42, 43, 56, 57, 58, 104, 106, 120, 122, 168, 170, 172, 184, 185, 186, 248, 249, 250, 251, 424, 428, 430, 440, 441, 444, 445, 446, 504, 505, 508, 509, 510, 511
```
All 35 target addresses contain mask 40. The target is closed under pairwise bitwise AND, and at each target address x its subset count modulo two equals the observed prime bit at x. A direct check establishes these properties without trusting the search.

Use the seven free input bits (positions 0,1,2,4,6,7,8). A monomial is named by the mask of its bit positions; mask 0 is the constant. One cubic ANF fitting all target reads is the XOR of the terms
```text
0, 1, 2, 3, 4, 5, 6, 7, 16, 17, 18, 19, 20, 22, 64, 65, 66, 68, 69, 70, 80, 82, 128, 129, 130, 144, 146, 192, 194, 256, 257, 260, 272, 320, 321
```
The evaluation matrix of all degree-at-most-three monomials has rank 35 on this target, versus rank 34 and an inconsistent data column on the listed source. The target cubic disagrees with the observed word on 46 of the full 128 addresses; it repairs the restricted bank only.

## Independent short certificate check (JavaScript)

```js
const A = [40,41,42,43,56,57,58,104,106,120,122,168,170,172,184,185,186,248,249,250,251,424,428,430,440,441,444,445,446,504,505,508,509,510,511];
const terms = [0,1,2,3,4,5,6,7,16,17,18,19,20,22,64,65,66,68,69,70,80,82,128,129,130,144,146,192,194,256,257,260,272,320,321];
const sieve = new Uint8Array(110000), P=[];
for(let p=2;P.length<8195;p++) if(!sieve[p]){
  P.push(p);
  for(let j=p*p;j<sieve.length;j+=p) sieve[j]=1;
}
if(P[8192]!==84047) throw Error("wrong fixture");
const observed = x => {
  let bit=0;
  for(let j=0;j<16;j++) bit^=((P[8192-512*j-x]-1)>>1)&1;
  return bit;
};
const subset=(m,x)=>(m&x)===m;
const pred=x=>terms.reduce((a,m)=>a^Number(subset(m,x)),0);
if(new Set(A).size!==35) throw Error("lane budget");
for(const x of A) {
  if((x&40)!==40 || !A.every(y=>A.includes(x&y))) throw Error("meet/plane");
  if(A.reduce((a,y)=>a^Number(subset(y,x)),0)!==observed(x)) throw Error("Pascal");
  if(pred(x)!==observed(x)) throw Error("cubic");
}
const misses=Array.from({length:512},(_,x)=>x).filter(x=>(x&40)===40&&pred(x)!==observed(x));
if(misses.length!==46) throw Error("scope");
```

The search used Hardy's ordered parity rejection with six fresh lanes instead of five. Minimality follows from the independently published barriers for smaller replacement sizes, not from needing to complete the whole six-swap census after this escaping witness is known.


## Completed census: nine escapes, all cubic

The full exact-six enumeration exhausted **416,484** survivor sets passing the meet-witness cover. Exactly **nine** directed moves are legal, all leaving the island and reaching distinct cubic targets of degree-at-most-three evaluation rank **35**. The only sources are the three banks with top triple {424,440,441}, one for each low mark 43,59,187. For each of those sources the three choices are:
```text
drop 252,253,254,255,506,507 ; add 172,428,430,444,445,446
drop 252,253,254,255,506,507 ; add 172,428,442,444,445,446
drop 252,253,254,255,506,510 ; add 172,428,442,444,445,446
```
Per-source eligible counts in the displayed bank order of the replay:
```text
25021, 28950, 27318, 28558, 24630, 23215, 26339, 22842, 21462, 22543, 22512, 21140, 19862, 19853, 18657, 19790, 22582, 21210
```
The full search replay is below. The parity pruning processes candidates in increasing numeric order, which is a topological order for subset inclusion. A missing meet involving the current largest fresh lane cannot be supplied by a later lane. Once the next lane is larger than a survivor, the survivor's parity is final. Each removal set and each increasing addition list are tried at most once.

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
 for(let i=0;i<35;i++)for(let j=i+1;j<35;j++)for(let k=j+1;k<35;k++)for(let l=k+1;l<35;l++)for(let m=l+1;m<35;m++)for(let n=m+1;n<35;n++){
  const drop=[i,j,k,l,m,n],dr=new Set(drop);if(drop.some(n=>wt[n].some(([a,b])=>!dr.has(a)&&!dr.has(b))))continue;eligible++;
  const K=A.filter((_,n)=>!dr.has(n)),KS=new Set(K);
  let dl=0,dh=0,tl=0,th=0;for(let index of drop){if(index<32)dl|=1<<index;else dh|=1<<(index-32);tl^=pc[A[index]][0];th^=pc[A[index]][1]}
  tl&=~dl;th&=~dh;
  const F=[], present=new Uint8Array(512);K.forEach(x=>present[x]=1);
  for(const x of R){
   let req=new Set(),p=1,flag=true;
   for(const y of K){if(sub(y,x))p^=1;let z=x&y;if(z===x||KS.has(z))continue;if(S.has(z)){flag=false;break;}req.add(z);if(req.size>5){flag=false;break;}}
   if(flag){let u=0,v=0;for(let y=0;y<35&&A[y]<x;y++){if(y<32)u|=1<<y;else v|=1<<(y-32);}F.push([x,[...req],p,pc[x][0]&~dl,pc[x][1]&~dh,u&~dl,v&~dh]);}
  }
  let chosen=[];
  function add(s,a,b){
   let rem=6-chosen.length;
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
 all.push([eligible-e0,valid-v0]);console.log({bank:all.length-1,eligible:eligible-e0,valid:valid-v0,example:escapes[0]});
}
console.log({eligible,passes,valid,escapes:escapes.length,example:escapes[0],all});
if(eligible!==416484||passes!==9||valid!==9||escapes.length!==9)throw Error("unexpected exact-six census");
```
