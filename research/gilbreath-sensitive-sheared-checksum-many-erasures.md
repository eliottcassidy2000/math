# Multiple flagged erasures with no repeated parity read

Extend the [one-erasure shear](https://github.com/eliottcassidy2000/math/blob/c1d469e09b2e59640dee08176fee3e6c830ffbad/research/littlewood-gilbreath-mixed-fault-no-reread-sheared-checksum.md) and the [fresh adaptive checksum](https://github.com/eliottcassidy2000/math/blob/d33efd0ea0c10d229185b91352a80c41cf6b9a53/research/gilbreath-full-adaptive-classification-no-reread-sensitive-checksum.md). A flagged erasure uses up a query, and neither it nor a successful query may be repeated. One other reply may be wrong.

**Theorem.** Let f be an n-bit Boolean function with an odd number of passing inputs. Suppose its largest coordinate sensitivity is s, n≥3r+7, and s≤n−r−1. Then with up to r erasures and one wrong reply, the optimal adaptive no-reread depth with arbitrary XOR masks is **n+r+2**.

1. Read all coordinates once. For each erased coordinate i try x_i XOR x_j with j among distinct unerased coordinates, until it gets a report. There are at least r+1 possible anchors j, so each erased coordinate is eventually covered. Different i cannot cause duplicate masks, since the anchors were all initially unerased. The n surviving replies form a triangular linear basis, possibly with one bad answer. Write the true vector and the observed vector in these coordinates. If e coordinates were replaced, at most e of the associated *input directions* changed: only the anchor directions acquire an extra sum of erased-coordinate unit vectors. Thus the new sensitive set J at the observed point has size at most s+e. Every mask queried so far has weight ≤3 in this new coordinate frame: a failed earlier replacement differs from the selected one by at most two anchor coordinates.
2. Let z≥e be the erasures already spent, and ℓ=r−z. If J is empty, the observed decision is correct. Otherwise prepare ℓ+2 masks containing J, with pairwise intersection exactly J, all of weight at least four. If |J|≥4, use J and ℓ+1 singleton extensions; there are enough fresh coordinates since n−s−e≥r+1−e≥ℓ+1. If |J|=1,2,3, give each mask a disjoint filler of size 4−|J|; n≥3r+7 guarantees room. In either case all masks are fresh in the physical frame as well.
3. Ask the first nonerased checksum. On agreement the error, if any, lies outside J. On disagreement the lie is spent and the true vector differs from the observed one in either zero directions or one direction in the checksum. Any other nonerased mask now gives the correct decision flip, because the two masks intersect exactly in J. With ℓ erasures left, the ℓ+2 masks suffice. The total cost is n+r+2.

For the lower bound erase the first r queries, leaving no information and a one-lie problem. As in the [mixed last pair argument](https://github.com/eliottcassidy2000/abstract-structures/blob/78b5ac677e23baec6c59ebc565ddab07fc205b7e/research/gilbreath-full-classification-one-lie-adaptive-star.md), odd total acceptance forces a mixed rank-(n−1) two-point fiber on honest prefixes. After the first answer which splits it, the candidate whose lie is unused can imitate the other through one more query, so at least two further queries are needed. This gives n+2 even allowing rereads after the first r erased queries.

## Two finite Gilbreath menus

For [the 18-toll 24-flag menu](https://github.com/eliottcassidy2000/math/blob/a52cad3bf788624c0edc6489e779e94a597efd61/research/gilbreath-five-bit-reverse-budgets-six-million-repair-jumps.md), there are 14 compulsory flags and four disjoint OR groups. The maximum sensitivity is 18: a passing assignment has one sensitive bit for each compulsory flag and each singleton-on group; a failing assignment can be repaired in one flip only if a single clause fails. Thus the theorem is exact for r≤5, in particular 28 reads at two erasures and **31** at five.

For [the 20-toll 24-flag menu](https://github.com/eliottcassidy2000/math/blob/7d9afe2b820c8b79f280339bcc308c2cc8e8b61c/research/gilbreath-systematic-adaptive-fanin-fresh-xor-exact-law.md), sensitivity is 20, so the exact range here is r≤3, in particular **29** at three. These budgets are for classification of the whole repair predicate, not for extending the arithmetic endpoint.

```js
function verify(){
const parity=x=>{let p=0;for(;x;x&=x-1)p^=1;return p;};
let seed=17773;const rng=n=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return (seed>>>0)%n;};
let total=0,max=0;
for(const parts of [[1,1,1,1,1,2,2,2,2],[1,1,1,1,1,1,1,2,2,2,2,2],[...Array(14).fill(1),2,3,2,3],[...Array(17).fill(1),2,3,2]]){
 const k=parts.length-parts.filter(z=>z>1).length,r=parts.length>20?3:parts.length>15?5:parts.filter(z=>z>1).length-2;
 let n=0;const C=parts.map(b=>{const q=((1<<b)-1)<<n;n+=b;return q;});const N=n+r+2;
 const f=x=>+C.every(a=>x&a);
 for(let ev=0;ev<35000;ev++){
 const x=ev===0?(1<<n)-1:rng(1<<n),era=new Set(ev===0?Array.from({length:r},(_,i)=>i):[]);while(era.size<r)era.add(rng(N));
 const lie=ev===0?n+r:rng(N+1), seen=new Set();let i=0,z=0,y=0;
 function read(v){if(!v||seen.has(v))throw Error("used mask");seen.add(v);let a=i++;if(era.has(a)){z++;return -1;}return parity(x&v)^+(a===lie);}
 const old=Array.from({length:n},(_,j)=>read(1<<j)),anchor=Array.from({length:k},(_,j)=>j).filter(j=>old[j]>=0);
 const M=Array.from({length:n},(_,j)=>1<<j),V=M.slice();
 for(let j=0;j<n;j++)if(old[j]<0){for(const h of anchor){const v=(1<<j)|(1<<h),q=read(v);if(q>=0){old[j]=q;M[j]=v;V[h]^=1<<j;break;}}}
 let yraw=0;for(let j=0;j<n;j++)if(old[j])yraw^=V[j];
 let ans=f(yraw),J=0,free=[];for(let j=0;j<n;j++)if(f(yraw^V[j])!==ans)J|=1<<j;else free.push(j);
 if(J){
 let w=0;for(let a=J;a;a&=a-1)w++;
 const take=Math.max(1,4-w),K=r-z+2; const L=[];
 for(let t=0;t<K;t++){let a=J;const size=w>=4&&t===0?0:take;for(let h=0;h<size;h++){if(!free.length)throw Error("filler");a|=1<<free.pop();}L.push(a);}
 function score(a){let v=0;for(let j=0;j<n;j++)if(a>>j&1)v^=M[j];const b=read(v);return b<0?-1:b^parity(v&yraw);}
 let a=-1,pos=0;while(a<0)a=score(L[pos++]);if(a){let b=-1;while(b<0)b=score(L[pos++]);ans^=b;}
 }
 if(ans!==f(x)||i>N)throw Error([parts,x,ans,f(x),i,N]);max=Math.max(max,i);total++;
 }}
return {total,max};}
console.log(verify());
```

Deterministic randomized replay: 140,000 input/fault cases with explicit maximum-length paths. The theorem itself proves all cases.
