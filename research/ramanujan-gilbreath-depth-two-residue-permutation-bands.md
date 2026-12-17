# The prime-3 wheel needs distinct residues, not consecutive half-gap bands

Let L and H be ordered triples of distinct positive half-gap values. Each triple must contain one representative of each residue modulo 3. Let W be the maximum of the two internal diameters and assume min(H)−max(L)>2W. For a run of consecutive primes above 3 whose half-gaps belong to L∪H, suppose the depth-two absolute-difference outputs exceed W and are all the same modulo 3. Then at most two exact period-four half-gap pieces cover the run apart from at most eight transition windows. In particular the run length is O(log(2+max(H))), independent of starting prime. This extends the [consecutive three-value bands](https://github.com/eliottcassidy2000/math/commit/7ac515ca876e163ef7af3f67ab46921f22f302f3) to every internal residue ordering and arbitrary widths. No sign sequence is read.

## Reduction and finite proof

If the two endpoint gaps of a triple lie in the same band, its depth-two output is at most W by the reverse triangle inequality. If they are in opposite bands, one inner difference is at least min(H)−max(L) and the other is at most W; the output exceeds W. In the latter case, the sign of the subtraction of inner magnitudes is known: cross-band magnitude minus same-band magnitude. Each first-layer absolute value uses only the order of its letters to determine its sign. Therefore each admissible edge depends only on the ordered residue lists of the two bands, together with the common output residue. The actual sizes disappear from the graph but are retained when decoding letters into gaps.

The states are two consecutive letters and the residue of their starting prime (1 or 2); the edge appends a third letter, tests the hot condition, checks the output residue, and verifies that all four endpoint primes are nonzero modulo 3. There are 6·6·3=108 such graphs. All 144 cyclic strongly connected components across the full enumeration are simple four-cycles; they appear in 54 phase graphs. A walk can meet at most two cyclic components and seven acyclic vertices, leaving at most eight noninternal transitions. Each long cycle piece has every fourth boundary in an actual prime progression of stride A at most 8 max(H). For any prime q not dividing A, a progression of at least 2q prime terms would have two distinct terms divisible by q, impossible. Thus the product of small primes up to half its length divides A; the elementary primorial estimate gives the logarithmic cap. This is a side-window result, not a claim about the prime-2 wall described in [Odlyzko's work](https://experts.umn.edu/en/publications/iterated-absolute-values-of-differences-of-consecutive-primes/).

## Actual nonconsecutive witness and the collision boundary

Consecutive primes 1404577, 1404581, 1404583, 1404617, 1404643, 1404649, 1404653 give half-gaps (2,1,17,13,3,2). Use L=(1,2,3), H=(13,15,17), W=4. The outputs are (15,12,6,9), all above W and zero modulo 3. Consecutivity was checked by integer sieving through 10^7. The example uses five of its six allowed values.

The distinct-residue hypothesis cannot simply be dropped from this prime-3-wheel proof. Take L=(3,4,6) and H=(31,32,33). At starting state (3,33;1), the two four-letter loops (3,33,33,3) and (3,33,33,6) may be concatenated arbitrarily. Every half-gap in those loops is zero mod 3, so all boundary residues remain 1. All depth-two outputs exceed W and are zero mod 3: the endpoints always have opposite bands, and each gap used is zero mod 3. A nonperiodic choice of the fourth letter gives arbitrarily long traces not coverable by two period-four pieces plus bounded transitions. This is a synthetic wheel trace only, not a claim of prime realizability. It is analogous to the [forced switching on the quadratic checkpoints](https://github.com/eliottcassidy2000/math/commit/0a5119f69600e87d9815ab197a14838e93cb0de8), where a congruence can certify legal switches without forcing a prime episode to end.

## Complete replay for the permutation hypothesis

```js
const mod=x=>(x%3+3)%3;
function values(p,a){return p.map(r=>a+=1+mod(r-a-1))}
function graph(L,H,y){
const V=[...values(L,0),...values(H,30)],n=72,E=Array.from({length:n},()=>[]);
for(let i=0;i<6;i++)for(let j=0;j<6;j++)for(let k=0;k<6;k++){
 if((i<3)===(k<3)||mod(Math.abs(Math.abs(V[i]-V[j])-Math.abs(V[j]-V[k])))!==y)continue;
 for(let r=1;r<=2;r++){const s=mod(r+2*V[i]);if(s&&mod(s+2*V[j])&&mod(s+2*V[j]+2*V[k]))E[2*(i*6+j)+r-1].push(2*(j*6+k)+s-1);}
}
const R=E.map((a,i)=>new Set([i,...a]));
for(let k=0;k<n;k++)for(let i=0;i<n;i++)if(R[i].has(k))for(let j of R[k])R[i].add(j);
const id=Array(n).fill(-1),C=[];for(let i=0;i<n;i++)if(id[i]<0){const l=[...R[i]].filter(j=>R[j].has(i));l.forEach(j=>id[j]=C.length);C.push(l);}
const cyc=C.map(l=>+(l.length>1||E[l[0]].includes(l[0]))),A=C.map(()=>new Set());let branch=false;
C.forEach((l,i)=>l.forEach(x=>{const es=E[x];for(const j of es)if(id[j]!==i)A[i].add(id[j]);if(cyc[i]&&es.filter(j=>id[j]===i).length!==1)branch=true;}));
const memo=[];function d(i){if(memo[i])return memo[i];const a=[...A[i]].map(d);return memo[i]=[cyc[i]+Math.max(0,...a.map(x=>x[0])),1-cyc[i]+Math.max(0,...a.map(x=>x[1]))];}
return {V,branch,lengths:C.filter((_,i)=>cyc[i]).map(c=>c.length),maxC:Math.max(...C.map((_,i)=>d(i)[0])),maxA:Math.max(...C.map((_,i)=>d(i)[1]))};
}
const P=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
const result=P.flatMap(L=>P.flatMap(H=>[0,1,2].map(y=>graph(L,H,y))));
if(result.length!==108 || result.filter(x=>x.lengths.length).length!==54 ||
  result.reduce((s,x)=>s+x.lengths.length,0)!==144 ||
  result.some(x=>x.branch||x.lengths.some(t=>t!==4)||x.maxC>2||x.maxA>7))
 throw Error('phase census');
```

The older [paired absolute-fold card](https://github.com/eliottcassidy2000/abstract-structures/commit/35ce9bcda106ef107ffc298501f1902268cc15a4) makes a similar distinction between the parity word and the physical itinerary. Here it is the prime wheel plus injective residue marks that forces the true period. A next test is to add another wheel prime only in the duplicate-residue branch, where the missing two-versus-three distinction can still be resolved precisely.
