# The absolute A,A,A,A,C wheel-conflict maximum is twelve

For the fixed four A tapes and one C tape of [Erdős's original upper bound 25](https://github.com/eliottcassidy2000/math/blob/5220e52902831549f8153660b4a1fdc357d44a36/research/erdos-gilbreath-aaaac-eleven-hole-conflict-absolute-bound.md), the maximum number of holes in any inclusion-minimal conflict is **exactly 12 at any spread**. The only seam primes supporting rank 12 are **127 and 131**. The [matching construction and integer lifts](https://github.com/eliottcassidy2000/math/blob/3ab621292d7c6c36f8a5d37cda765b69db7d2688/research/heraclitus-gilbreath-aaaac-hall-wheel-twelve-hole-conflicts.md) prove the lower bound, with each seam the only saturated prime in its corresponding lift. This new all-prime enumeration supplies the upper bound and the exhaustive list of seam primes at equality. It does not assert those tape patterns occur on consecutive primes.

## Why the finite scan suffices even without assuming only one bad prime

Suppose an inclusion-minimal conflicting hole set H has at least three members. Every individual tape portion is locally admissible: a locally inadmissible portion would contain a minimal local conflict of size one or two (from the exhaustive local bank below), itself a proper subset of H. There are six compatible slots on each of the five tapes, so |H|≤30. At any saturated prime p there are at most 235+30 occupied integer sites, so p≤265; the largest prime in this range is 263. Choose any saturated prime. Each hole must hit a residue not occupied by the marks and distinct from every other hole's residue at this prime, else removing it would keep the prime saturated. Thus the set of holes gives a matching from exactly the missing classes to distinct locally compatible slots. This necessity holds regardless of how many other primes saturate. Integer translations reduce to residues, and one A tape can always be placed at residue zero; sort the remaining A shifts because the A tapes are identical. This covers any spread and any physical tape ordering.

## Packetized scan

At a fixed prime, after fixing the four A shifts, compute which residues their augmented union cannot hit, using all locally eligible individual holes before resolving any slot capacity. For each such missing residue, intersect the bitmask of C shifts offering that residue. Precomputed 8-residue packets implement these intersections simultaneously. That is a necessary but not sufficient filter: the subsequent exact matching reads the missing classes of the *marks* and enforces slot exclusivity. In particular, availability of both 142 and 288 in a residue union must not be confused with permission to select both on one A tape.

All 56 eligible primes are tested below. A maximum of zero means that some shift configurations already saturate with marks alone but no positive rank passes the slot test; −1 means no shift configuration passes the matching test, including rank zero. The ranks below three are not needed for the upper bound; when more than one prime is allowed to saturate, the local argument was only asserted for hole sets of size at least three.

```js
const [AA,CC]=[[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,8,18,24,30,38,44,50,60,68,72,78,84,92,102,108,110,114,122,128,134,138,140,144,152,162,170,180,182,192,194,198,204,212,222,224,234,242,248,254,260,270,278,282,284,290,294]];
const T=[AA,AA,AA,AA,CC];
function prime(p){if(p<2)return false;for(let q=2;q*q<=p;q++)if(p%q===0)return false;return true;}
const primes=Array.from({length:264},(_,i)=>i+2).filter(prime);
function admissible(U){return primes.every(p=>p>U.length||new Set(U.map(x=>x%p)).size<p);}
function local(a) {
 const H=Array.from({length:a.at(-1)-1},(_,i)=>i+1).filter(x=>!a.includes(x)&&admissible(a.concat(x))),bad=[];
 const M=1<<H.length;
 for(let s=1;s<M;s++){const b=H.filter((_,i)=>s>>i&1);if(!admissible(a.concat(b))&&b.every((_,i)=>admissible(a.concat(b.filter((_,j)=>i!==j)))))bad.push(b);}
 return [H,bad];
}
const [AH,AX]=local(AA),[CH,CX]=local(CC);
if(String(AH)!=="58,82,142,150,162,190,288"||String(AX)!=="142,288"||String(CH)!=="12,42,168,200,228,240"||CX.length)throw Error("local families");
const L=[AH,AH,AH,AH,CH].map(H=>({H}));function solve(p){
const F=(1n<<BigInt(p))-1n,E=Array.from({length:p},(_,j)=>1n<<BigInt(j));const P=T.map((A,b)=>E.map((_,s)=>{
  let m=0n,h=0n;for(const x of A)m|=E[(x+s)%p];for(const x of L[b].H)h|=E[(x+s)%p];return [m,m|h];
}));
const [A,,,,C]=P;

// C-shift intersection in 8-residue packets. Shift j is a bit.
const K=Math.ceil(p/8),all=F,V=Array.from({length:p},(_,r)=>C.reduce((v,x,j)=>x[1]&E[r]?v|E[j]:v,0n));
const mask=Array.from({length:K},(_,k)=>{
 const w=[all];for(let i=1;i<256;i++){const l=i&-i,j=31-Math.clz32(l),r=k*8+j;w[i]=r<p?w[i^l]&V[r]:0n;}return w;
});
const f=Array.from({length:K},(_,i)=>BigInt(8*i));

let best=null,bestN=-1,cnt=0, rows=new Map();
function check(sh,U){
 const h=[];for(let j=0;j<p;j++)if(U&E[j])h.push(j);
 if(h.length<bestN)return;
 const q=h.map(j=>L.flatMap(({H},b)=>H.flatMap((x,k)=>(x+sh[b])%p===j?[[b,x,(b<4&&(x===142||x===288))?8:k]]:[]))).sort((a,b)=>a.length-b.length);
 const H=[];function go(i,S){if(i===q.length)return true;for(const [b,x,k] of q[i]){const B=1n<<BigInt(9*b+k);if(S&B)continue;H.push([b,x]);if(go(i+1,S|B))return true;H.pop();}return false;}
 if(go(0,0n)){
  if(h.length>bestN){cnt=0;rows.clear();bestN=h.length;best={p,sh,H,classes:h};}
  cnt++;
  const key=sh.slice(0,4).map(a=>sh.slice(0,4).map(x=>(x+p-a)%p).sort((x,y)=>x-y).concat((sh[4]+p-a)%p).map(x=>String(x).padStart(3,"0")).join(",")).sort()[0];
  if(!rows.has(key)){
   const m=Array.from({length:q.length+1},()=>new Map());function count(i,S){if(i===q.length)return 1;const t=m[i];if(t.has(S))return t.get(S);let c=0;for(const [b,x,k] of q[i]){const B=1n<<BigInt(9*b+k);if(!(S&B))c+=count(i+1,S|B);}t.set(S,c);return c;}
   rows.set(key,count(0,0n));
  }
 }
}
for(let i=0;i<p;i++){const mi=A[0][0]|A[i][0],gi=A[0][1]|A[i][1];for(let j=i;j<p;j++){
 const mj=mi|A[j][0],gj=gi|A[j][1];for(let k=j;k<p;k++){
 const mk=mj|A[k][0],miss=F^(gj|A[k][1]);let S=all;for(let j=0;j<K&&S;j++){const m=Number((miss>>f[j])&255n);if(m)S&=mask[j][m];}
 for(let l=0;S;l++,S>>=1n)if(S&1n)check([0,i,j,k,l],F^(mk|C[l][0]));
 }}}
return {p,best,bestN,cnt,orbits:rows.size,choices:[...rows.values()].sort((a,b)=>a-b)};
}

function lift(p,sh,H){
 const U=T.map((a,b)=>a.concat(H.filter(([i])=>i===b).map(([,x])=>x)));
 const P=Array.from({length:235+H.length-1},(_,i)=>i+2).filter(prime);
 let t=[0n,0n,0n,0n,0n],M=1n;
 for(const q of P.filter(q=>q<=73||q===p)){
  const miss=U.map(a=>Array.from({length:q},(_,i)=>i).find(j=>a.every(x=>x%q!==j)));
  const r=q===p?sh:miss.map(u=>(miss[0]-u+q)%q),z=BigInt(q),a=Number(M%z);
  let c=1;while(c*a%q!==1)c++;
  t=t.map((v,i)=>v+M*BigInt(((r[i]-Number(v%z)+q)*c)%q));M*=z;
 }
 t=t.map((x,i)=>x+2n*BigInt(i)*M);
 const mark=T.flatMap((a,i)=>a.map(x=>t[i]+BigInt(x))),hole=H.map(([i,x])=>t[i]+BigInt(x));
 if(new Set(mark.concat(hole)).size!==235+H.length)throw Error("physical overlap");
 const full=B=>P.filter(q=>new Set(B.map(x=>x%BigInt(q))).size===q).join();
 if(full(mark.concat(hole))!==String(p)||hole.some((_,i)=>full(mark.concat(hole.filter((_,j)=>j!==i)))))throw Error("CRT");
 return t.map(String);
}

const expected=[[2,0,4],[3,0,14],[5,0,69],[7,0,209],[11,0,1000],[13,0,1819],[17,0,4844],[19,0,7314],[23,0,14949],[29,1,15],[31,1,35],[37,2,1],[41,4,3],[43,2,41],[47,4,3],[53,3,59],[59,4,15],[61,5,3],[67,6,6],[71,7,8],[73,7,13],[79,7,18],[83,10,1],[89,10,5],[97,10,3],[101,11,1],[103,10,6],[107,11,1],[109,11,2],[113,11,6],[127,12,1],[131,12,1],[137,10,1],[139,9,1],[149,2,1],[151,9,1],[157,-1,0],[163,-1,0],[167,-1,0],[173,-1,0],[179,-1,0],[181,-1,0],[191,-1,0],[193,-1,0],[197,-1,0],[199,-1,0],[211,-1,0],[223,-1,0],[227,-1,0],[229,-1,0],[233,-1,0],[239,-1,0],[241,-1,0],[251,-1,0],[257,-1,0],[263,-1,0]];
const seen=primes.map(p=>{const z=solve(p);return [p,z.bestN,z.orbits];});
if(JSON.stringify(seen)!==JSON.stringify(expected))throw Error("global seam census");
```
