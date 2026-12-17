# Classifying the width-13 four-gram collisions that hide even the full mod-5 tape

For positive integer half-gap tapes of length 13, retain both four-letter ends and the directed four-gram multiset. First failure means the first leading entry not equal to 1, counting the half-gap row as depth 0. The model is all-prime wheel admissibility, allowing either independent starts at each prime or a single shared start residue at each prime. Nothing here certifies two actual consecutive-prime windows.

[Sharp width 13](https://github.com/eliottcassidy2000/math/blob/9571c5c540814d028e2030307e8c0887d5bd149b/research/gilbreath-fourgram-sharp-all-prime-admissible-width-thirteen.md) admits opposite-depth tapes. [The original mod-5 bit fails](https://github.com/eliottcassidy2000/math/blob/29f5750e9f4691751343e964c58f7bd55a78960f/research/heraclitus-gilbreath-width-thirteen-five-wheel-bit-collision.md); [Littlewood's arbitrary-modulus family](https://github.com/eliottcassidy2000/math/blob/1c425be9160bb3de224b1420fe1febba6b72d3cb/research/littlewood-gilbreath-sharp-fourgram-arbitrary-modulus-collision.md) defeats the entire residue tape. The new result is a **complete classification** when the tapes agree modulo 5, and therefore sharp spans for **every modulus divisible by 5**. The prefix/scan separation is an instance of the [addressed fold audit](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fold-right-edge-preimages-and-addressed-bit-audits.md): first divergence bounds the known safe prefix, not the later free coordinates.

## Exact form of all the collisions

Up to exchange, the only possible form is
```
A = 1,2,4,8, 16,2,4,8, y, 2,4,8, z
B = 1,2,4,8, y, 2,4,8, 16,2,4,8, z .
```
The complete wheel restrictions below force y>16 for any distinct pair congruent modulo 5. The first seven entries already give A's failure at depth 6. On B the first four rows begin with 1, and its fifth position folds to y−15, so B first fails at depth 4. Both tapes exchange loops rooted at the same three-letter state (2,4,8), which explains the equal four-gram record without enumeration.

Here are the restrictions on y and z. Unlisted residues are allowed:
- Both models: y≡1 mod 15, z≠2 mod 3 and z≠4 mod 5.
- Separate starts: y mod 7 may be 0, 2, 3, 5, 6. If y is 2, 3 or 6 mod 7, respectively forbid z mod 7 in {1}, {3,5} or {3,4}.
- Shared starts: y mod 7 may be 0, 2 or 5. For y≡2 forbid z≡1; for y≡5 forbid z≡3 (mod 7). At p=11 forbid (y,z)=(7,5),(9,4); at p=13 forbid (2,3),(5,11),(6,4), written as residue pairs for the indicated prime.

These tables use partial sums in half-gap units: multiplication by 2 permutes the residues at each odd prime, and for p=2 all offsets are even. There are at most 28 sites before taking the union, so primes ≥29 are automatic.

## Sharp span at every modulus divisible by 5

Let M be divisible by 5, L=lcm(M,15), and y be the first number of the form 16+jL with j≥1 in one of the allowed mod-7 classes above. (The only positive smaller choice congruent to 16 mod 15 is 1, which fails mod 7.) If y≢2 mod 7, the lowest z is 1. Otherwise the lowest z is 3, except for shared starts with y≡2 mod 13, where it is 6. These choices follow by testing z=1,…,6 in the exact small-prime tables. Since consecutive eligible y differ by at least 15 and tail costs vary by at most 5, the first eligible y gives the unique least-span pair up to exchange. Its span is 2(59+y+z).

| M | Separate-start minimum | Shared-start minimum |
|---:|---:|---:|
| 5 | 182, (y,z)=(31,1) | 242, (61,1) |
| 10 | 272, (76,1) | 452, (166,1) |
| 35 | 366, (121,3) | 366, (121,3) |

Thus even reading every gap modulo 5 is insufficient. This sharpens the existing *existence* of fixed-modulus collisions by specifying all width-13 mod-5 collisions and pricing their shortest physical span. It makes no claim about minima for M not divisible by 5.

## Why the classification is exhaustive

If the failures differ, the shared first four gaps must be safe: the live possibilities are (1,2,4,6) and (1,2,4,8) by the mod-3 and mod-5 prefix wheels. The inventory fixes the hidden multiset, since each hidden letter contributes four times and contributions from the pinned ends are known. Enumerate its five-position permutations. Cancel identical position-index four-grams on the two sides and match the remaining four-grams by all bijections, imposing equality of corresponding letters. Every real pair induces such a matching. Coarsenings are allowed throughout: naming two different classes does not require distinct values.

Orient the pair with the later failure first. At its first unequal position j, that tape still has leading one through the row of depth j−1 (one-based position). Enumerate the exact next values by inverting the right-edge absolute-difference folds, starting from 1. All preceding literal positions in the second tape must agree. Finally test both wheel models at odd primes through 23, and require coordinatewise equality in the mod-5 test. In both modes exactly one marked pattern/prefix survives: the loop exchange displayed above with gap 5 of A equal to 16. The replay exhausts these equality and finite residue tests without imposing a cap on y or z.

```js
function perm(a){if(!a.length)return [[]];return a.flatMap((v,i)=>perm(a.filter((_,j)=>j!==i)).map(p=>[v,...p]));}

function shape(w){
 const k=4,idx=Array.from({length:w},(_,i)=>i),H=idx.slice(k,w-k),out=new Map();
 for(const h of perm(H)){
  const B=idx.slice();for(let i=0;i<H.length;i++) B[H[i]]=h[i];
  const D=idx.slice(0,w-k+1).filter(l=>B.slice(l,l+k).some((x,i)=>x!==l+i));
  if(!D.length)continue;
  function step(i,mask,parent){
   if(i===D.length){
    const M=new Map(),A=parent.map(x=>{if(!M.has(x))M.set(x,M.size);return M.get(x);}),C=B.map(j=>A[j]);
    if(A.every((x,i)=>x===C[i]))return;
    out.set(A.join(",")+"|"+C.join(","),[A,C,M.size]);return;
   }
   for(let j=0;j<D.length;j++)if(!(mask&(1<<j))){
    const q=parent.slice();let ok=true;
    for(let t=0;t<k;t++){
      const a=q[D[i]+t],b=q[B[D[j]+t]];
      if(a===b)continue;
      if(a<4&&b<4){ok=false;break;}
      const x=Math.min(a,b),y=Math.max(a,b);
      for(let z=0;z<w;z++)if(q[z]===y)q[z]=x;
    }
    if(ok)step(i+1,mask|(1<<j),q);
   }
  }step(0,0,idx);
 }
 return [...out.values()];
}
function admits(A,B,n,p,joint=true){
 const x=Array(n).fill(0);x[0]=1%p;x[1]=2%p;const all=(1<<p)-1;
 function mask(a){let s=0,m=1;for(const g of a){s=(s+x[g])%p;m|=1<<s;}return m;}
 function walk(i){if(i===n){let a=mask(A),b=mask(B);return joint?(a|b)!==all:a!==all&&b!==all;}
 for(let a=0;a<p;a++){x[i]=a;if(walk(i+1))return true;}
 return false;}
 return walk(2);
}
function ad(A,B,n,p,x0,joint=true){
 const x=Array(n).fill(-1), all=(1<<p)-1;for(let j=0;j<x0.length;j++){let t=A[j],z=x0[j]; if(x[t]!==-1&&x[t]!==z)return false; x[t]=z;}
 function mask(a){let s=0,m=1;for(const g of a){s=(s+x[g])%p;m|=1<<s;}return m;}
 function walk(i){if(i===n){let a=mask(A),b=mask(B);return joint?(a|b)!==all:a!==all&&b!==all;}
 if(x[i]>=0)return walk(i+1);for(let a=0;a<p;a++){x[i]=a;if(walk(i+1))return true;}x[i]=-1;return false;}
 return walk(0);
}

function ex(a){
 a=a.slice();const tail=[];
 for(let n=a.length;n>0;n--){tail.push(a[n-1]);for(let j=0;j<n-1;j++)a[j]=Math.abs(a[j]-a[j+1]);}
 let x=new Set([1]);
 for(const b of tail.reverse()){const y=new Set;for(const v of x){y.add(b+v);if(b>=v)y.add(b-v);}x=y;}
 return [...x].filter(z=>z>0);
}

const all=shape(13), P={};
for(const joint of [false,true])for(const v of [6,8])P[joint+":"+v]=all.filter(a=>[3,5].every(p=>ad(...a,p,[1,2,4,v].map(t=>t%p),joint)));
function admit(A,B,p,V,mode,eq){
 let R=V.map(v=>v===null?null:v%p);
 function mask(a){let s=0,m=1;for(const i of a){s=(s+R[i])%p;m|=1<<s;}return m;}
 function g(i){
  if(i===R.length){const a=mask(A),b=mask(B),f=(1<<p)-1;if(eq&&!A.every((j,k)=>R[j]===R[B[k]]))return false;return mode?(a|b)!==f:a!==f&&b!==f;}
  if(R[i]!==null)return g(i+1);
  for(let z=0;z<p;z++){R[i]=z;if(g(i+1)){R[i]=null;return true;}} R[i]=null;return false;
 }
 return g(0);
}
function pref(k,w){let a=[[1,2,4,w]];for(let n=4;n<k;n++)a=a.flatMap(q=>ex(q).map(x=>[...q,x]));return a;}
const R={};
for(const mode of [false,true])for(const w of [6,8]){
 let out=[];
 for(const [A,B,k] of P[mode+":"+w]){
  for(let j=4;j<9;j++){if(A[j]===B[j])continue;
   for(const a of pref(j+1,w)){
    const V=Array(k).fill(null);let ok=true;
    for(let i=0;i<=j;i++){const h=A[i];if(V[h]!==null&&V[h]!==a[i]){ok=false;break;}V[h]=a[i];}
    if(!ok||A.slice(0,j).some((x,i)=>V[B[i]]!==null&&V[B[i]]!==V[x]))continue;
    for(let i=0;i<j;i++)V[B[i]]=V[A[i]];
    if(V[B[j]]===V[A[j]])continue;
    if(![3,5,7,11,13,17,19,23].every(p=>admit(A,B,p,V,mode,false)))continue;
    const m=A.slice(4,9).reduce((s,x,i)=>s+(x!==B[i+4]?1<<i:0),0);
    out.push([m,A,B,V,j,admit(A,B,5,V,mode,true)]);
   }
   // Larger first separation is possible only when all these earlier pairs are equal,
   // already imposed by the literal equalities through j−1.
  }
 }
 R[mode+":"+w]=out;
}

function eq(a,b){if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify([a,b]));}
eq(all.length,505);
const expected=[[17,[0,1,2,3,4,1,2,3,5,1,2,3,6],[0,1,2,3,5,1,2,3,4,1,2,3,6],[1,2,4,8,16,null,null],4,true]];
for(const mode of [false,true]){
 eq(R[mode+":6"].filter(x=>x[5]),[]);
 eq(R[mode+":8"].filter(x=>x[5]),expected);
}
const pair=(y,z)=>[[1,2,4,8,16,2,4,8,y,2,4,8,z],[1,2,4,8,y,2,4,8,16,2,4,8,z]];
function good(y,z,p,common){
 const [a,b]=pair(y,z);
 const v=w=>{const S=[0];for(const x of w)S.push((S.at(-1)+x)%p);return S;};
 return common?new Set(v(a).concat(v(b))).size<p:[a,b].every(w=>new Set(v(w)).size<p);
}
const primes=[3,5,7,11,13,17,19,23];
for(const common of [false,true]){
 const rows={};for(const p of primes){rows[p]=[];for(let y=0;y<p;y++){
  const zs=[];for(let z=0;z<p;z++)if(good(y,z,p,common))zs.push(z);
  if(zs.length<p)rows[p].push([y,zs]);
 }}
 console.log({common,rows});
}

function take(d,common){
 let a=15,b=d;while(b){[a,b]=[b,a%b];}
 const L=d*15/a, ok=common?[0,2,5]:[0,2,3,5,6];
 let y=16+L;while(!ok.includes(y%7))y+=L;
 let z=1;while(!primes.every(p=>good(y,z,p,common)))z++;
 const formula=y%7!==2?1:common&&y%13===2?6:3;
 eq(z,formula);return [d,y,z,2*(59+y+z)];
}
const values=[5,10,15,20,25,30,35,60,210,420].map(d=>[take(d,false),take(d,true)]);
eq(values[0],[[5,31,1,182],[5,61,1,242]]);
console.log(values);

```
