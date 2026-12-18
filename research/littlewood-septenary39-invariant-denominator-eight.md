# The first Fano-invariant septenary cover occurs at denominator eight

A balanced anchored width-39 septenary bank, if one exists, has the [forced Fano triple demand](https://github.com/eliottcassidy2000/math/blob/8215b881750260ae694d7c17425a836d2c0a2b73/research/septenary-balanced39-simple-deficit-and-alternating-rectangles.md), a 35-by-35 matrix D. The [distance bounds](https://github.com/eliottcassidy2000/math/blob/d01473caf5cd65dc0c88d1d7f5d6328900735ea3/research/septenary39-four-exit-trades-and-order-four-cover.md) force symmetry breaking in a 39-row bank. Here we ask a complementary question: which **positive integral multiples dD** occur as the triple demand of a multiset of permutations invariant under the full marked Fano group?

**Exactly d=8,12,16,20,… occur.** At the first allowed scale, the 312 permutations can even be taken distinct. Equivalently the smallest common denominator of a nonnegative Fano-invariant fractional realization is eight. This is not a bank of 39 permutations or a proof that such a bank is impossible.

## Two local reads force divisibility by four

The group GL(3,2) acts on permutations by g⁻ᵀ π g⁻¹. Its 46 orbits partition all 5,040 rows. Let C denote the triple incidence count of one entire orbit. Order triples lexicographically in the binary labels 1 to 7. For every orbit, two cell reads obey

    2 C(123,123) + C(123,145) ≡ 0 mod 4.

The same combination is 5 on D. Therefore any invariant multiset reaching dD requires 4|d. This uses the orbit counts of two named cells, not modular reduction of unmarked total row count.

## The capacity obstruction at four

At d=4, the cell (124,124) demands eight units. Among all 46 orbits, only four can contribute to it without individually overshooting some cell of 4D. Their orbit representatives and contributions are

    1234567 → 4     1234657 → 3     1254637 → 2     2143576 → 6.

No orbit on this list can be taken twice. The only way to sum to eight is 2+6. After removing those two forced orbits, only the orbit of 1367452 fits anywhere without a capacity violation. That orbit makes zero contribution to (123,123), where six are still needed. This rules out d=4.

## Multiples eight and twelve

The six distinct orbits of representatives 1234567, 1234657, 1432567, 1237465, 1256437, 1367452 have sizes 28,42,42,168,24,8 and sum to 8D. The orbit multiplicities in the replay give 12D. Since 2 and 3 generate every integer ≥2 by nonnegative addition, these are all the required positive multiples of four.

The distinction from an ordinary search is that this builds exact synchronized *averages*, not an integral choice of one eighth of the rows. An actual attaining bank would have to choose 39 individual permutations, with every prescribed transport exact. The obstruction also explains why averaging cannot land in denominators two or four even though the target itself is integral.

## Exact replay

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
const bas=perms.filter(P=>V.every(i=>((i&1?P[0]:0)^(i&2?P[1]:0)^(i&4?P[3]:0))===P[i-1]));
const GA=bas.map(P=>[V.map(i=>P.indexOf(i)+1),V.map(x=>V.find(y=>V.every(z=>dot(y,P[z-1])===dot(x,z))))]);
if(GA.length!==168)throw Error("group");
const act=(P,[gi,gt])=>gi.map(i=>gt[P[i-1]-1]);
const C=new Map(),visited=new Set();
for(const P of perms)if(!visited.has(P.join())){
 const O=[...new Map(GA.map(g=>{const Q=act(P,g);return [Q.join(),Q]})).values()];
 O.forEach(Q=>visited.add(Q.join()));const c=new Uint16Array(1225);
 for(const Q of O)for(const i of cells(Q))c[i]++;
 C.set(P.join(""),c);
}
if(C.size!==46||visited.size!==5040)throw Error("orbits");
for(const c of C.values())if((2*c[0]+c[9])%4)throw Error("mod-four certificate");
if(2*desired[0]+desired[9]!==5)throw Error("target");
const good=(m,c)=>c.every((t,i)=>t<=m[i]), scaled=d=>desired.map(v=>v*d);
const candidates=[...C].filter(([k,c])=>c[36]&&good(scaled(4),c))
 .map(([k,c])=>[k,c[36],good(scaled(2),c)]);
if(JSON.stringify(candidates)!=='[["1234567",4,false],["1234657",3,false],["1254637",2,false],["2143576",6,false]]')throw Error("d=4 eligible orbits");
// Directly check the cap for two copies of each candidate.
for(const [k] of candidates)if(C.get(k).every((v,i)=>2*v<=4*desired[i]))throw Error("double copy");
const residual=scaled(4).map((v,i)=>v-C.get("1254637")[i]-C.get("2143576")[i]);
const left=[...C].filter(([k,c])=>good(residual,c)).map(([k])=>k);
if(left.join()!=="1367452"||residual[0]!==6||C.get(left[0])[0]!==0)throw Error("d=4 residual");
const check=(d,L)=>{
 const S=new Uint16Array(1225);
 for(const [w,k] of L)for(let i=0;i<S.length;i++)S[i]+=k*C.get(w)[i];
 if(S.some((v,i)=>v!==d*desired[i]))throw Error("target multiple");
};
check(8,["1234567","1234657","1432567","1237465","1256437","1367452"].map(w=>[w,1]));
check(12,[["2143576",2],["1234657",2],["1235476",1],["1254637",1],["1275463",1],["1237465",1]]);
```
