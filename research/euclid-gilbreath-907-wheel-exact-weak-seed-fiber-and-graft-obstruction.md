# Gilbreath: exact weak-seed certification from indexed wheel data

Dec 22, 2026. Extends [Fermat's 137/139-wheel weak-seed diagonal](https://github.com/eliottcassidy2000/math/blob/010fe7e5b9f24f2d29a198bd030147f07cac60c3/research/fermat-gilbreath-137-wheel-weak-seed-287805-diagonal-certificate.md). Finite indexed-wheel theorem, not an infinite prime conjecture proof.

## A genuine seed obstruction

Use precisely Fermat's bit tape of the first 2^20 positive half-gaps starting from 3, fixed endpoints 3 and 16290089, and greedy earliest/latest compatible integer addresses E_i,L_i. K=74999 is the seed prefix length in half-gaps. Define a full legal ordered tape by choosing E_j for j<i and L_j for j>=i. The resulting seam is legal because E_(i-1)<L_i; all named modulo-4 bits and the fixed endpoints are preserved. Each raw half-gap obeys Fermat's sharp indexed bound.

At cutoff137, graft at i=72291, where integer addresses 913711 and 914041 meet to form half-gap165. The 121 half-gaps from index72171 through72291 have depth120 absolute-difference apex **86**. Therefore the required binary row120 is not implied by the whole cutoff137 candidate list, all indexed bits and both anchors. This is an actual compatible ordered tape, not an independent-box upper failure. At cutoff389 the graft at i=74560 with addresses944971 and945127 has half-gap78, and the 121-gap window STARTING at i has apex13. It retains the correct leading wall through120 (checked directly on the unchanged first120 gaps). Thus even rather more wheel data does not logically force the seed.

Exact samples (cutoff / first gap rank of bad window / apex): 137/72171/86; 139,149,151,157,163/59657/66; 173,181/46075/49; 199/74422/60; 251,257,263,269,277,283/70045/14; 293,307,317,331,347,367,389/74560/13. A bounded search of the 100 largest cap ranks at higher cutoffs found no bad extreme or middle graft, but is not a certificate. The proof of the obstruction needs only the two explicit grafts.

## Exact local-window certification by projecting the genuine ordered fiber

At cutoff907, the first 74999 gaps are not uniquely determined: 130 named internal positions have E_i != L_i, first at i=66155. But a depth120 cell reads only 122 consecutive named integer positions. For each affected window (one containing a flexible position) enumerate exactly the strictly increasing matching-bit candidate selections between E_j and L_j. Any such local window extends to a full compatible tape by grafting the earliest prefix before it and latest suffix after it: the first local address >= E_first > E_previous, last <= L_last < L_next. Conversely every full compatible tape restricts to one of the enumerated choices. Thus the enumeration tests the exact local image, rather than independent gap boxes or only one completion.

Unaffected windows are fixed. The greedy earliest reference has whole row120 max1, and its leading wall stays one through120; the first 120 raw half-gaps are all fixed because the first flexible index is66155. The affected windows have the following exact counts, including their fixed/reference completions:

| cutoff | flexible positions in seed | affected windows | exact local completions | max apex |
|---:|---:|---:|---:|---:|
|907|130|5368|42425|1|
|919|77|3678|18047|1|
|937|41|2182|8468|1|
|947|20|928|3567|1|
|953|8|542|1377|1|
|967|3|124|490|1|

At cutoff971 there is no remaining flexibility in this prefix. This is the exact first uniqueness cutoff among prime cutoffs (at967 three positions still vary: ranks74809,74810,74811). The weaker property of a binary row is forced already at907, so we do not need to reconstruct the whole seed. Lower cutoffs than907 not exhaustively tested here.

Combining the unconditional-in-this-model seed at907 with Fermat's weaker suffix wheel139 transports the leading wall through absolute rank292391 for EVERY compatible full cutoff907 tape. In particular the previous 217392 appended-gap weak-seed certificate no longer needs a separately supplied binary row on this stronger coarse chart. This is not a new bound on actual Gilbreath verification, which is known much farther computationally; it is a robust seed certificate over an entire ambiguity fiber. An infinite recurring coarse seed is still missing.

## Auxiliary first-row exact upper

For cell |a_i-a_(i+1)|, fix the middle integer x_i=c[j]. Its exact maximum over local legal endpoints is the larger of (L_(i+1)+pred(j)-2c[j])/2 and (2c[j]-E_(i-1)-succ(j))/2, with pred the last matching-bit candidate below j capped at L_(i-1), succ the first matching-bit candidate above j floored at E_(i+1). Maximize over feasible j. This is sharp by the same greedy graft. At cutoff137 in the seed prefix, 212170 middle candidates yield a strict first-row cap improvement at 44421 cells, largest improvement18. But ordinary two-row independent-box propagation still leaves 72514 hot cells at row120 (compared with73996 without the sharp first row); no seed proof follows from that local cap tightening alone.

## Self-contained exact replay (JavaScript)

The sieve generates the known indexed bit tape for convenience. The subsequent calculation uses only its bits, endpoint, and the bounded wheel candidate list; the baseline is the earliest completion, not exact true-prime magnitudes. Set cut=907 for main certificate, cut=137 or389 for bad graft. Counts above correspond to the specified K and no early abort except failed apex.

```js
const M=16290089,N=1<<20,K=74999,cut=907;
const f=new Uint16Array(M+1);
for(let q=3;q*q<=M;q+=2)if(!f[q])
 for(let x=q*q;x<=M;x+=2*q)if(!f[x])f[x]=q;
let p=[],c=[];
for(let x=3;x<=M;x+=2){if(!f[x])p.push(x);if(!f[x]||f[x]>cut)c.push(x);}
if(p[N]!==M)throw Error("bit tape");
let E=new Int32Array(N+1),L=new Int32Array(N+1);
for(let i=1,j=0;i<=N;i++){do{j++}while((c[j]^p[i])&2);E[i]=j;}
for(let i=N-1,j=L[N]=c.length-1;i>=0;i--){do{j--}while((c[j]^p[i])&2);L[i]=j;}
function apex(g){let a=g.slice();for(let r=a.length-1;r>0;r--)for(let j=0;j<r;j++)a[j]=Math.abs(a[j]-a[j+1]);return a[0];}
function graft(i,s){let x=j=>c[j<i?E[j]:L[j]];return apex(Array.from({length:121},(_,j)=>(x(s+j)-x(s+j-1))/2));}
if(cut===137)console.log("graft",graft(72291,72171));
if(cut===389)console.log("graft",graft(74560,74560));
if(cut>=907){
 let starts=new Set(),flex=[];
 for(let i=1;i<=K;i++)if(E[i]!==L[i]){flex.push(i);for(let s=Math.max(0,i-121);s<=Math.min(i,K-121);s++)starts.add(s);}
 let a=Int32Array.from({length:K},(_,j)=>(c[E[j+1]]-c[E[j]])/2);
 let wall=1;
 for(let r=0;r<120;r++){wall=Math.abs(wall-2*a[0]);if(wall!==1)throw Error("wall");for(let j=0;j<K-r-1;j++)a[j]=Math.abs(a[j]-a[j+1]);}
 if(Math.max(...a.slice(0,K-120))>1||flex[0]<=120)throw Error("baseline");
 let test=0,max=0;
 for(let s of starts){
   let x=new Int32Array(122);
   function go(j,prev){
     if(j===122){test++;let A=apex(Array.from({length:121},(_,k)=>(x[k+1]-x[k])/2));max=Math.max(max,A);if(A>1)throw Error("bad local window "+s);return;}
     let i=s+j;
     for(let k=Math.max(prev+1,E[i]);k<=L[i];k++)if(!((c[k]^p[i])&2)){x[j]=c[k];go(j+1,k);}
   }
   go(0,-1);
 }
 console.log({cut,flex:flex.length,first:flex[0],windows:starts.size,test,max});
}
```

## Three archive-first bridges, exact scopes

- [S147 unicyclic square-sum Hamilton paths](https://github.com/eliottcassidy2000/math/blob/62d9bc39817e22d0befd50cec5f8fd56efd3611b/05-knowledge/results/session147_square_sum_20261103/unicyclic/THEOREM.md): classify forced/optional deletions before enumerating paths. Here forced positions are retained exactly and only windows touching optional positions need replay.
- [S129 PRIMEGAME weighted control triangle](https://github.com/eliottcassidy2000/math/blob/62d9bc39817e22d0befd50cec5f8fd56efd3611b/05-knowledge/results/session129_primegame_tournament_partition_20261031/README.md): product integrality does not guarantee executability. Here independent gap upper/lower boxes do not imply an ordered wheel completion; the graft test preserves the actual monotone guard.
- [S143 index-11 tournament polynomial repair](https://github.com/eliottcassidy2000/math/blob/62d9bc39817e22d0befd50cec5f8fd56efd3611b/05-knowledge/results/session143_magic_square_cyclic_bridges_20261103/CHECKPOINT3.md): full labeled adjacency recovers information lost to ordinary polynomial calculus. Here row120 is decided before all named prime positions are uniquely recovered. The finite observable can be easier than the full carrier, not a new algebraic equivalence.

Next: lower the exact seed cutoff by decomposing ambiguity into components and caching overlapping local completions; more importantly find a uniform seed theorem for growing rank rather than a fixed finite checked tape.
