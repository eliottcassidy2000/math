# Four-lane replacements stay inside the quartic island

For the same fixed mask 40 at prime 84,047, the 18-bank component remains the full component even when four lanes may be replaced at a time. Exactly 36 directed legal four-swaps are incident to the component and all endpoints are internal. Any escape that keeps the 35-driver guarantee and the fixed plane must now change at least five lanes in one move. This is a finite fixture, not a claim that five lanes suffice or a bound on Gilbreath's wall.

Continue [Nemenyi's three-swap test](https://github.com/eliottcassidy2000/math/blob/030295c7997a8975049d6228f74778346d8bb47a/research/gilbreath_pascal_35_lane_three_swap_barrier_20261215.md). Apply its meet-witness vertex-cover test to every four-lane removal (39,493 pass). For each possible new lane, each meet with an unchanged lane must either still be present or be among the added lanes. A meet landing on a removed lane rejects the candidate outright; otherwise record its forced additions. On survivors, the XOR of new downset-incidence signatures must equal the XOR of the four removed signatures. Hash projected signatures of pairs, then join two pairs with the required XOR, keeping their indices strictly ordered so each quadruple is tested once (34,627,812 pass to the force and fresh-lane tests). Those tests check all obligations, all fresh meets and every fresh lane's target parity. Together with the survivor tests, they are sufficient. The old 18 banks are connected by smaller swaps, and their quartic witness from the two-swap proof still applies to all of them.

Archive transfers: [first failing switching cut](https://github.com/eliottcassidy2000/abstract-structures/commit/b5cb8f31061e4183e014d842f7abb4bba6044683) distinguishes the size of a local move from global connectivity; [marked endpoint rectangles](https://github.com/eliottcassidy2000/abstract-structures/commit/32505592a126fdb60f77cf1d35f79a1a2ac28f2b) warn that identical marginals are not enough to assemble the whole object; [two-quota guards](https://github.com/eliottcassidy2000/abstract-structures/commit/228aa4e59b6484a5715b12dc7af52c67379f5c18) suggest separating survivors' fixed requests from fresh addresses.

## Exact replay (JavaScript)

```js
const replay=()=>{
const C=[40,41,42,56,57,58,104,106,120,122,168,170,184,185,186,248,249,250,251,252,253,254,255,504,505,506,507,508,509,510,511];
const T=[[296,312,313],[296,297,312],[296,297,360],[296,297,440],[296,440,441],[424,440,441]];
const B=[43,59,187].flatMap(r=>T.map(t=>[...C,r,...t].sort((a,b)=>a-b)));
const D=Array.from({length:512},(_,x)=>x).filter(x=>(x&40)===40), sub=(a,b)=>(a&b)===a;
const P=[],s=new Uint8Array(110000);
for(let x=2;P.length<8195;x++)if(!s[x]){P.push(x);for(let j=x*x;j<s.length;j+=x)s[j]=1;}
if(P[8192]!==84047)throw Error("prime fixture");
const obs=Array(512);
for(const x of D){let v=0;for(let j=0;j<16;j++)v^=((P[8192-512*j-x]-1)>>1)&1;obs[x]=v;}

const banks=new Set(B.map(x=>x.join()));let eligible=0,matched=0,valid=0;const escapes=[];
for(const A of B){
const S=new Set(A),R=D.filter(x=>!S.has(x)),q=A.map((_,i)=>1n<<BigInt(i)),own=new Map(A.map((x,i)=>[x,i])),wt=Array.from({length:35},()=>[]);
const ga=Array.from({length:512},(_,x)=>A.reduce((m,y,i)=>sub(x,y)?m|q[i]:m,0n));
for(let i=0;i<35;i++)for(let j=i+1;j<35;j++){const k=own.get(A[i]&A[j]);if(k!==i&&k!==j)wt[k].push(q[i]|q[j]);}
const info=R.map(x=>A.map((y,j)=>[j,x&y,own.get(x&y)]));
for(let i=0;i<35;i++)for(let j=i+1;j<35;j++)for(let k=j+1;k<35;k++)for(let l=k+1;l<35;l++){
const ix=[i,j,k,l],drop=q[i]|q[j]|q[k]|q[l];if(ix.some(u=>wt[u].some(w=>(w&drop)===0n)))continue;
eligible++;
const keep=A.filter((_,z)=>!ix.includes(z)), h=(ga[A[i]]^ga[A[j]]^ga[A[k]]^ga[A[l]])&~drop;
const candidate=[],forces=[],sv=[];
for(let a=0;a<R.length;a++){const x=R[a];let need=new Set(),bad=false;for(const [z,m,b] of info[a]){
if(ix.includes(z)||m===x)continue;
if(b!==undefined){if(ix.includes(b)){bad=true;break;}}
else {need.add(m);if(need.size>3){bad=true;break;}}
}if(!bad){candidate.push(x);forces.push([...need]);sv.push(ga[x]&~drop);}}
const hash=new Map();
for(let a=0;a<candidate.length;a++)for(let b=a+1;b<candidate.length;b++){const h=sv[a]^sv[b];if(!hash.has(h))hash.set(h,[]);hash.get(h).push(128*a+b);}
for(let a=0;a<candidate.length;a++)for(let b=a+1;b<candidate.length;b++){
for(const enc of hash.get(h^sv[a]^sv[b])??[]){const c=enc>>7,d=enc&127;if(c<=b)continue;matched++;
const N=[candidate[a],candidate[b],candidate[c],candidate[d]];
if([a,b,c,d].some(u=>forces[u].some(x=>!N.includes(x))))continue;
if(N.some(x=>{let parity=0;for(const y of keep)if(sub(y,x))parity^=1;for(const y of N){const z=x&y;if(!keep.includes(z)&&!N.includes(z))return true;if(sub(y,x))parity^=1;}return parity!==obs[x];}))continue;
valid++;const target=[...keep,...N].sort((u,v)=>u-v);
if(!banks.has(target.join()))escapes.push([A,ix.map(z=>A[z]),N,target]);
}}
}
}
return {eligible,matched,valid,escapeCount:escapes.length,escapes:escapes.slice(0,10)};
};
const x=replay();
if ([x.eligible,x.matched,x.valid,x.escapeCount].join() !== "39493,34627812,36,0") throw Error(JSON.stringify(x));
console.log(x);
```


## Independent ordered decoder and exact-four move geometry

The [ordered replay](../04-computation/experiments/gilbreath-35-lane-four-swap-ordered-replay.js) independently obtains the same 39,493 surviving removals and 36 legal moves. It chooses new lanes in increasing numeric order. Every fresh nontrivial meet is below the newly added lane, so it must already be in the prefix or the kept bank. The new lane's own downset parity is likewise already final: a larger outsider cannot belong to its downset. Testing those constraints on insertion leaves exactly the 36 valid complete swaps after the final survivor-signature test. This works at arbitrary prescribed swap size and is not the same search as hashing all candidate pairs.

Within the product of three low choices and six high choices, an exact-four move must change the low choice and change all three high lanes to a disjoint triple. The high disjointness graph consists of a 3-leaf star and two isolated vertices (the last displayed triple is the center). Thus the exact-four move graph is the categorical product of the triangle with that star, plus six isolated vertices. Its 12-vertex nonisolated component is connected and bipartite, with three degree-six vertices and nine degree-two vertices. That explains the 36 directed moves without counting them as distinct new banks.
