# Row 110 from coarser raw data: 27,056 gap magnitudes erased at row two

On the first 262,144 half-gaps between odd primes, ending at 3,681,151, **27,056** individual raw half-gap magnitudes can be replaced by independent finite palettes. Every completion has the **identical entire row two**, not merely a matching numerical bound at row 110. It therefore gives exactly the same odd binary lane at 110, the even-lane cap 2, and leading-one checks. The cap-only two-bit envelope gives a wholly binary row at 128, with no extra exact integer-lane heights read at 110.

For comparison, [the paired sum construction](https://github.com/eliottcassidy2000/math/blob/56fb18fde0a701dc6d085b785e6b362d55e904e6/research/lagrange-gilbreath-row110-paired-sum-erasure-certificate.md) keeps a sum mark on each chosen pair and directly checks row-110 cones. Here the local constraint forgets the change **108 rows earlier**. The [backward quotas](https://github.com/eliottcassidy2000/math/blob/8b2d7a1bd8cea9e1744d3b7b4ed0655457a0d5b7/research/heraclitus-gilbreath-backward-wall-quotas-optimal-sparse-reads.md) supply the cap-only tail.

## The three-site constraint and the exact optimal bank for its named offers

Write F(a,b,c)=abs(abs(a-b)-abs(b-c)), the two-row output. For a raw site i, keep all other raw values fixed. An alternate x must leave F at the three outputs starting i−2,i−1,i unchanged. The first test already leaves at most four possibilities including the original: write y=g_(i−1), A=abs(g_(i−2)−y), B=F(g_(i−2),y,g_i). Then abs(y−x) is A+B or A−B if nonnegative, giving x=y±(A±B). Keep only positive integers of the original parity that pass all three tests. The first three raw sites and the last two are left exact so the early wall is fixed and every tested site has a full range of incident triples. This gives 30,405 individually eligible offers.

Now choose simultaneously between keeping each site exact and using its **entire** allowed palette. A proposal is valid precisely when F is constant at its original value on every product of three consecutive choices. To maximize the number of coarsened sites, walk across the raw input with a four-state register storing which of the last two sites were coarsened. When adding the next site, exhaust its three-site product and retain the highest count per state; future triples only use those two selection bits. Backtracking gives an exact optimum for the stated fixed palettes and boundary restrictions. No optimization over narrower sub-palettes or different metadata is claimed. This handles interactions rather than just spacing changes apart. Restricting each offered alternative to a move of at most two already certifies 8,411 raw sites.

The optimum for full fixed palettes selects 27,056 sites: 25,404 with two choices, 1,307 with three, and 345 with four. Largest spread is 62 half-gap units. The verifier checks 354,623 local choices, then uses the least value in each palette as a representative, giving pre-seed maximum 1, even/odd row-110 maxima (2,1), and the binary deadline at 128. Thus at least 2^25404 * 3^1307 * 4^345 independent raw completions pass. The palette design uses the exact prime reference once; subsequent certification from the supplied palettes does not need the hidden selection. These completions need not be consecutive-prime rows, and the result does not prove infinite renewal.

## Replay (JavaScript)

```js
function blindDP(N=262144,F=[]){
 const S=new Uint8Array(4000000),P=[];for(let i=2;P.length<N+2;i++)if(!S[i]){P.push(i);for(let j=i*i;j<S.length;j+=i)S[j]=1;}
 const A=Uint16Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2),blocked=new Uint8Array(N),opts=[];
 for(const j of F)for(let i=Math.max(0,j-2);i<=Math.min(N-1,j+2);i++)blocked[i]=1;
 const f=(a,b,c)=>Math.abs(Math.abs(a-b)-Math.abs(b-c));
 for(let i=0;i<N;i++){
   const L=[A[i]];
   if(i>=3&&i<N-2&&!blocked[i]){
   const y=A[i-1],a=Math.abs(A[i-2]-y),k=f(A[i-2],y,A[i]);const candidates=new Set();
   for(const w of [a+k,a-k])if(w>=0)for(const z of [y+w,y-w])if(z>0&&((z^A[i])&1)===0&&z!==A[i])candidates.add(z);
   for(const z of candidates){
     let safe=true;for(let j=i-2;j<=i;j++){
       const a=A[j],b=A[j+1],c=A[j+2];
       if(f(j===i?z:a,j+1===i?z:b,j+2===i?z:c)!==f(a,b,c)){safe=false;break;}
     }
     if(safe)L.push(z);
   }}
   opts.push(L);
 }
 let last=[0,-1e9,-1e9,-1e9],before=new Uint8Array(4*N), out=null;
 for(let i=0;i<N;i++){
   const now=[-1e9,-1e9,-1e9,-1e9],m=opts[i].length;
   const base=i>=2?f(A[i-2],A[i-1],A[i]):0;
   for(let p=0;p<4;p++)if(last[p]>=0)for(let b=0;b<=(m>1);b++){
     const h=((p<<1)|b)&3, score=last[p]+b;
     if(score<=now[h])continue;
     let ok=true;
     if(i>=2){
       const X=p&2?opts[i-2]:[A[i-2]],Y=p&1?opts[i-1]:[A[i-1]],Z=b?opts[i]:[A[i]];
       outer:for(const x of X)for(const y of Y)for(const z of Z)if(f(x,y,z)!==base){ok=false;break outer}
     }
     if(ok){now[h]=score;before[i*4+h]=p;}
   }
   last=now;
 }
 let state=last.indexOf(Math.max(...last));const J=[];
 for(let i=N-1;i>=0;i--){if(state&1)J.push([i,opts[i].slice().sort((a,b)=>a-b)]);state=before[i*4+state];}J.reverse();
 return {eligible:opts.filter(x=>x.length>1).length,selected:J.length,triple:J.filter(x=>x[1].length===3).length,first:J[0],last:J.at(-1),J};
}
function verify(J,N=262144){
 const sieve=new Uint8Array(4000000),P=[];for(let i=2;P.length<N+2;i++)if(!sieve[i]){P.push(i);for(let j=i*i;j<sieve.length;j+=i)sieve[j]=1;}
 const A=Uint16Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2),v=A.slice(),pal=new Map(J);
 const f=(a,b,c)=>Math.abs(Math.abs(a-b)-Math.abs(b-c));let H=2166136261,choices=0;
 for(const [i,L] of J){if(i<3||!L.includes(A[i])||L.some(z=>z<1||((z^A[i])&1)))throw Error("palette");v[i]=L[0];H=Math.imul(H^i,16777619);for(const z of L)H=Math.imul(H^z,16777619);}
 for(let i=0;i<N-2;i++){const B=f(A[i],A[i+1],A[i+2]);for(const a of pal.get(i)??[A[i]])for(const b of pal.get(i+1)??[A[i+1]])for(const c of pal.get(i+2)??[A[i+2]]){if(f(a,b,c)!==B)throw Error(i);choices++;}}
 let top=0;for(let t=0;t<110;t++){top=Math.max(top,v[0]);for(let i=0;i<N-t-1;i++)v[i]=Math.abs(v[i+1]-v[i]);}
 const G=[],A0=[];let oe=[0,0];for(let i=0;i<N-110;i++){const x=v[i];oe[i&1]=Math.max(oe[i&1],x);if(i&1)G.push(x);else A0.push(2-(x&1));}
 if(top>1||oe[0]>2||oe[1]>1)throw Error("seed");
 let r=0,g=G,a=A0;
 while(a.some(x=>x>1)){
   if(a[0]>1)throw Error("post-wall");const b=[];
   for(let i=0;i<a.length-1;i++){const c=g[i],x=a[i],y=a[i+1];b.push(Math.max((x^y)&1,x-c-(c^(y&1)),y-c-(c^(x&1))));}
   a=b;g=g.slice(1).map((x,i)=>x^g[i]);if(++r>9)throw Error("deadline");
 }
 return {top,oe,settled:110+2*r,choices,bag:(H>>>0).toString(16),prime:P.at(-1)};
}
const result=blindDP();
const {J,eligible,selected,triple}=result;
const four=J.filter(x=>x[1].length===4).length;
const spread=Math.max(...J.map(x=>x[1].at(-1)-x[1][0]));
if(eligible!==30405||selected!==27056||triple!==1307||four!==345||spread!==62)throw Error("bank");
const v=verify(J);
if(v.prime!==3681151||v.top!==1||v.oe.join()!=="2,1"||v.settled!==128||v.choices!==354623||v.bag!=="a0d62e0f")throw Error(JSON.stringify(v));
console.log({eligible,selected,triple,four,spread,...v});
```
