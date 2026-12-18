# The Singer normalizer realizes every Fano scale from three onward

Let D be the [forced balanced septenary triple transport](https://github.com/eliottcassidy2000/math/blob/8215b881750260ae694d7c17425a836d2c0a2b73/research/septenary-balanced39-simple-deficit-and-alternating-rectangles.md). For **every integer d≥3**, dD has a nonnegative integer permutation multiset invariant under a full Singer normalizer of order **21**. Scales one and two are impossible *under that normalizer*. This supplies a sharp normalizer threshold and gives unrestricted feasibility for every d≥3. It does not decide unrestricted d=1,2 or show that all realizations at those scales are impossible.

The idea is to impose *more* symmetry than Singer order seven, but less than all of GL(3,2). The full marked Fano group [admits only multiples of four](https://github.com/eliottcassidy2000/math/blob/011b66c848bde137eaf752585313537f711812c6/research/littlewood-septenary39-invariant-denominator-eight.md); passing to its odd normalizer preserves a nontrivial Frobenius action without that constraint. This replaces the asymptotic [integer averaging result](https://github.com/eliottcassidy2000/math/blob/accabcdaf15296e40450c4f24760534f61c979a2/research/septenary-fano-singer-cofinite-scales.md) with explicit small generators.

## Construction

Use g with basis images (2,4,3) over F₂. The subgroup normalizing ⟨g⟩ consists of precisely the 21 matrices h with hg=g^k h for some k=1,…,6. Its action on row permutations is h^(−T) P h^(−1). It has 254 orbits on the 5,040 permutations. For each of d=3,4,5, the table in the replay specifies complete orbits by zero-based lexicographic representative, together with their multiplicities. Including each orbit with the listed multiplicity gives exactly dD in all 1,225 cells. The three scales generate every integer ≥3 (subtract three repeatedly). Multiplicity is allowed.

One compact d=3 witness consists of five full 21-orbits and two 3-orbits used twice each. The representative words are 1237456, 1246537, 1534627, 2134567, 2751634 for the big orbits and 2431576, 3756124 for the short ones. The count is 105+12=117 rows.

## Sharpness inside the normalizer

At d=1 only 16 orbits fit their individual cell capacities, and their union misses a required cell. At d=2 only 79 fit. Start from residual 2D and branch on the next positive cell with fewest eligible orbits. Subtract the chosen orbit; at sibling branches exclude earlier orbit choices hitting the same cell. Multiplicities are allowed by keeping a chosen orbit available on its own branch up to full residual capacity. This enumerates all possibilities: every completion must contain one of the listed orbits, so use its first selected member of that list to assign its branch. The complete replay closes in 205 nodes. No integer-optimizer status is used as a proof.

The carrier principle is the same as the [intrinsic Petersen seam](https://github.com/eliottcassidy2000/math/blob/main/research/paley-nine-petersen-seam-and-vertex-degree-laws.md) distinction between an intrinsic marked substructure and full symmetry, while [the Fano signed invariant lift](https://github.com/eliottcassidy2000/math/blob/2810d86983f9c9f9a2f3a8d4b9e28a6c4e8d9756/research/hardy-septenary39-unscaled-signed-lattice-realization.md) shows why signed feasibility did not decide the first scale. The [near-capacity Gilbreath guard](https://github.com/eliottcassidy2000/math/blob/8a5014cf29a58fe758923ffaa06010b5b5430fdb/research/gilbreath-hub-near-capacity-physical-word-gluing.md) similarly keeps physical choices attached to a smaller symmetry ledger rather than replacing existence by a marginal count. These are methodological transfers only.

## Standalone JavaScript check

```js

const V=[1,2,3,4,5,6,7], T=[];
const dot=(x,y)=>{let z=x&y;z^=z>>2;z^=z>>1;return z&1;};
const idx=A=>A.reduce((n,x)=>n|1<<(x-1),0);
for(const a of V)for(const b of V)for(const c of V)if(a<b&&b<c)T.push([a,b,c]);
const ID=new Map(T.map((S,i)=>[idx(S),i]));
const desired=new Uint8Array(35*35).fill(1);
for(const [j,S] of T.entries()){
 if(!(S[0]^S[1]^S[2])){
  const u=V.find(x=>S.every(y=>!dot(x,y)));
  for(const [k,R] of T.entries())if(!R.includes(u)&&!(R[0]^R[1]^R[2]))desired[35*j+k]++;
 }else{
  const L=Array.from({length:4},()=>[]);
  for(const v of V)L[S.filter(i=>!dot(i,v)).length].push(v);
  desired[35*j+ID.get(idx(L[2]))]++;
  for(const a of L[1])for(const b of L[1])if(a<b)desired[35*j+ID.get(idx([L[0][0],a,b]))]++;
 }
}

const perms=[];function perm(R,A){if(!A.length){perms.push(R);return;}for(const x of A)perm([...R,x],A.filter(y=>y!==x));}perm([],V);
const cells=P=>T.map((S,j)=>35*j+ID.get(idx(S.map(x=>P[x-1]))));

const keys=["1234567","1234657","1432567","1237465","1256437","1367452","2143576","1235476","1254637","1275463","1245367","1243576","1257634","1234576"];
const bas=perms.filter(P=>V.every(i=>((i&1?P[0]:0)^(i&2?P[1]:0)^(i&4?P[3]:0))===P[i-1]));
const GA=bas.map(P=>[V.map(i=>P.indexOf(i)+1),V.map(x=>V.find(y=>V.every(z=>dot(y,P[z-1])===dot(x,z))))]);
const orbit=key=>GA.map(([gi,gt])=>gi.map(i=>gt[Number(key[i-1])-1]));

const g=V.map(x=>(x&1?2:0)^(x&2?4:0)^(x&4?3:0)),mul=(a,b)=>b.map(i=>a[i-1]);
const gp=[];let t=V;for(let i=0;i<6;i++){t=mul(t,g);gp.push(t);}
const norm=GA.filter(([h])=>gp.some(t=>mul(h,g).join()===mul(t,h).join()));
const ix=new Map(perms.map((p,i)=>[p.join(),i])),O=new Map(),seen=new Set;
for(let i=0;i<perms.length;i++)if(!seen.has(i)){
 const P=perms[i];const U=[...new Set(norm.map(([gi,gt])=>ix.get(gi.map(j=>gt[P[j-1]-1]).join())))];
 for(const u of U)seen.add(u);O.set(i,U);
}
const cols=[...O].map(([i,U])=>{const x=new Uint8Array(1225);for(const u of U)for(const k of cells(perms[u]))x[k]++;
 return [i,Array.from(x).flatMap((v,k)=>v?[[k,v]]:[])];});
function no(d){
 const R=Array.from(desired,v=>v*d),B=new Set(),stack=[];let nodes=0;const eligible=cols.filter(([i,C])=>C.every(([j,v])=>R[j]>=v));
 const first=Array.from({length:1225},(_,k)=>eligible.filter(([i,C])=>C.some(([j])=>j===k)));
 function go(){nodes++;
  const live=new Set(eligible.filter(([i,C])=>!B.has(i)&&C.every(([k,v])=>R[k]>=v)).map(([i])=>i));
  let L=null;for(let k=0;k<1225;k++)if(R[k]){const U=first[k].filter(([i])=>live.has(i));if(!U.length)return false;if(!L||U.length<L.length)L=U;}
  if(!L)return true;
  const T=[];for(const [i,C] of L){for(const [k,v] of C)R[k]-=v;stack.push(i);if(go())return true;stack.pop();
   for(const [k,v] of C)R[k]+=v;B.add(i);T.push(i);}
  for(const i of T)B.delete(i);return false;
 }
 const ok=go();return {d,eligible:eligible.length,nodes,ok,stack};
}
const W={
3:[[18,1],[38,1],[392,1],[720,1],[985,2],[1396,1],[2130,2]],
4:[[60,1],[70,1],[91,1],[106,1],[110,1],[119,1],[269,1],[288,1],[514,1],[729,1],[985,2],[1182,1],[2130,1]],
5:[[15,1],[23,1],[60,1],[78,1],[119,1],[269,2],[288,2],[363,1],[566,1],[616,1],[744,1],[985,1],[1210,1],[1262,1],[2130,1]]
};
for(const [d,L] of Object.entries(W)){const R=new Int16Array(1225);for(const [i,w] of L)for(const u of O.get(i))for(const k of cells(perms[u]))R[k]+=w;
 if(R.some((v,k)=>v!==Number(d)*desired[k]))throw Error("witness "+d);
 console.log([d,L.map(([i,w])=>[perms[i].join(""),O.get(i).length,w])]);}
const a=no(1),b=no(2);
if(norm.length!==21||O.size!==254||a.ok||a.nodes!==1||a.eligible!==16||b.ok||b.nodes!==205||b.eligible!==79)throw Error(JSON.stringify([a,b]));
console.log([norm.length,O.size,a,b]);

```
