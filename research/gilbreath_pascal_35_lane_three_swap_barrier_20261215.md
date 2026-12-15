# Three-lane replacements cannot leave the quartic island

**Finite exact, same prime 84,047 and fixed mask 40 as [the 18-bank two-swap component](gilbreath_pascal_35_lane_two_swap_quartic_island_20261215.md).** The same 18 banks form the entire component even allowing three lanes to be replaced at once. There are 90 directed valid three-swaps from the 18 banks and every endpoint stays inside. In particular any path to a different bank in this plane that keeps the full 35-driver guarantee must at some point replace **at least four** lanes. This does not assert that a four-swap escape exists, or apply to other planes.

The new pruning step retains the **meet witnesses** of each lane before averaging parity. For a removed lane r, every pair x,y of old lanes other than r with x AND y=r forces at least one of x,y to be removed too. Otherwise the unchanged pair would demand r in the new bank. Thus the other removals must be a vertex cover of the meet graph for r. This necessary test applies at arbitrary swap size. The earlier survivor signature screen applies after it; a final closure check and parity at the new lanes make the full test sufficient. Analogous marking: the archive's [joint switch legality](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/joint-switch-legality/README.md) separates individual moves from shared obstructions. Here the graph is a meet graph on read addresses, not the tournament edge graph. The proof uses the current prime tape only through its actual lane parities and does not imply pointwise Gilbreath.

## Recompute the exact census (JavaScript)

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
const banks=new Set(B.map(x=>x.join()));let eligible=0,tested=0,valid=0;
for(const A of B){
 const S=new Set(A),R=D.filter(x=>!S.has(x)),q=A.map((_,i)=>1n<<BigInt(i));
 const sig=x=>A.reduce((m,u,i)=>sub(x,u)?m|q[i]:m,0n);
 const ga=Array.from({length:512},(_,x)=>sig(x)), own=new Map(A.map((x,i)=>[x,i])), wt=Array.from({length:35},()=>[]);
 for(let i=0;i<35;i++)for(let j=i+1;j<35;j++){const k=own.get(A[i]&A[j]);if(k!==i&&k!==j)wt[k].push(q[i]|q[j]);}
 const rr=R.map(x=>ga[x]), H=new Map();
 for(let a=0;a<R.length;a++)for(let b=a+1;b<R.length;b++)for(let c=b+1;c<R.length;c++){
  const h=rr[a]^rr[b]^rr[c];if(!H.has(h))H.set(h,[]);H.get(h).push((a*128+b)*128+c);
 }
 for(let i=0;i<35;i++)for(let j=i+1;j<35;j++)for(let k=j+1;k<35;k++){
  const drop=q[i]|q[j]|q[k];if([i,j,k].some(l=>wt[l].some(w=>(w&drop)===0n)))continue;eligible++;
  const keep=A.filter((_,l)=>l!==i&&l!==j&&l!==k),KS=new Set(keep), h=(ga[A[i]]^ga[A[j]]^ga[A[k]])&~drop;
  for(const d of [0n,q[i],q[j],q[k],q[i]|q[j],q[i]|q[k],q[j]|q[k],drop])for(const enc of H.get(h|d)??[]){
   tested++;const N=[R[enc>>14],R[enc>>7&127],R[enc&127]], NS=new Set(N);
   if(N.some(x=>{let p=0;
    for(const y of keep){const z=x&y;if(!KS.has(z)&&!NS.has(z))return true;if(sub(y,x))p^=1;}
    for(const y of N){const z=x&y;if(!KS.has(z)&&!NS.has(z))return true;if(sub(y,x))p^=1;}
    return p!==obs[x];
   }))continue;
   valid++;const Z=[...keep,...N].sort((a,b)=>a-b);
   if(!banks.has(Z.join()))throw Error("three-swap escape");
  }
 }
}
if([eligible,tested,valid].join()!=="9324,8686738,90")throw Error("census");
```

The 9,324 eligible removal triples above survive the meet-witness screen out of 117,810 bank/removal triples. A four-swap search can use the same screen and hash pair sums rather than materializing every outside quadruple.
