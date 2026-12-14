# All constant shared phase counts allow sharp signed rectangles

The [seven-phase theorem](https://github.com/eliottcassidy2000/math/commit/ad08d66fbeeef897d7816eba521489770357a5d0) left one phase per mixed cell and applied the signed grid. This handles arbitrary constant phase count: leave **one, two, or three** consecutive phases, including the formerly untreated c≡0 and c≡2 branches. Multiple vacancies in a mixed cell are a genuine resource, not a single marked-column prescription.

**Theorem.** Take two odd-order index-two primes with immediate order growth, where c, the gcd of the two doubling orders, is constant throughout the prime-power rectangle. For a,b≥1, the exact maximum count of negation-invariant Schur triples modulo p^a q^b is
```
2 floor((a+b+2cab)/3).
```
This includes 7–79 (c=3), 71–239 (c=7), and 23–199 (c=11), at arbitrary positive depths. It is a signed matching statement; the ordinary unrestricted problem is not a necessary input.

## Local rail, then weighted donors

As in the earlier signed phase lift, mixed cell (i,j) has two sign-quotient classes per phase modulo c; axis cells have one. Let h be the residue of c mod 3 chosen in {1,2,3}. Leave the h phases 0,…,h−1 at each mixed cell. Tile the rest by contiguous three-column phase packets: two sign-quotient Schur triples per three columns, preserving negation upon lifting. Their total contribution is 2(c−h)ab/3 sign-quotient triples.

Inside the residual grid a whole mixed *phase pair* is a donor. Its two sign labels can absorb any prescribed target sign class of lower height in one coordinate and equal height in the other, irrespective of the target phase. In the unchanged coordinate take both donor terms equal to half the target. In the changing coordinate choose one upper term of the needed exponent modulo c, and take the second as the target minus that term. Their scaled residues mod the changing prime are opposites of the same exponent; therefore their relative phases agree and their relative signs differ. The order of doubling modulo the base prime is divisible by c, which makes the shared exponent readable at that modulus. This is where the [relative-phase register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) matters: it is not determined by either isolated sign sheet.

## Three-level extension and 27 small corners

Add three new columns of heights. In the first row, use phase zero in each new cell to absorb that height's new pure axis target. In each other phase of that row, and in every phase of every other row, the two upper cells donate to the two signs at the bottom cell. This covers the full strip, including all three new axis vertices. Transpose for three new rows. Reduce a,b to positive residues in {1,2,3} so the grid remains nonempty.

That leaves exactly 27 corners indexed by (a,b,h)∈{1,2,3}³. The explicit certificates below use only donor pairs and achieve floor((a+b+2hab)/3) for each corner. They were found by choosing a number of donor phase pairs per mixed cell and matching those donors to still available single targets. The verifier needs only check disjoint literal relations and the target count, not reproduce the search. Thus the residual count plus the phase packet contribution is floor((a+b+2cab)/3); lifting doubles it. The sign quotient's vertex count supplies the matching upper bound.

## Replay

Each corner row encodes (source height i, source height j, source phase, target height i, target height j, target phase, target relative sign). The replay reconstructs the CRT-coordinate Schur relations using integer arithmetic and checks the actual orbit labels, not only the abstract grid. It covers all three phase residues at the three stated prime pairs, with a,b≤8 (192 cases).
```js
const corners=[
[1,1,1,[[1,1,0,1,0,0,0]]],
[1,2,1,[[1,1,0,1,0,0,0],[1,2,0,0,2,0,0]]],
[1,3,1,[[1,1,0,1,0,0,0],[1,2,0,0,2,0,0],[1,3,0,0,3,0,0]]],
[2,1,1,[[1,1,0,1,0,0,0],[2,1,0,2,0,0,0]]],
[2,2,1,[[1,1,0,1,0,0,0],[2,2,0,2,0,0,0],[2,1,0,0,1,0,0],[1,2,0,0,2,0,0]]],
[2,3,1,[[1,2,0,1,0,0,0],[2,3,0,2,0,0,0],[2,1,0,0,1,0,0],[2,2,0,0,2,0,0],[1,3,0,0,3,0,0]]],
[3,1,1,[[1,1,0,1,0,0,0],[2,1,0,2,0,0,0],[3,1,0,3,0,0,0]]],
[3,2,1,[[1,2,0,1,0,0,0],[2,1,0,2,0,0,0],[3,2,0,3,0,0,0],[3,1,0,0,1,0,0],[2,2,0,0,2,0,0]]],
[3,3,1,[[1,2,0,1,0,0,0],[2,2,0,2,0,0,0],[3,3,0,3,0,0,0],[3,1,0,0,1,0,0],[3,2,0,0,2,0,0],[2,3,0,0,3,0,0],[1,3,0,1,1,0,0],[2,1,0,1,1,0,1]]],
[1,1,2,[[1,1,1,1,0,0,0],[1,1,0,0,1,0,0]]],
[1,2,2,[[1,1,0,1,0,0,0],[1,2,1,0,2,0,0],[1,2,0,1,1,1,0]]],
[1,3,2,[[1,1,0,1,0,0,0],[1,2,1,0,2,0,0],[1,3,0,0,3,0,0],[1,2,0,1,1,1,0],[1,3,1,1,1,1,1]]],
[2,1,2,[[1,1,0,1,0,0,0],[2,1,1,2,0,0,0],[2,1,0,0,1,0,0]]],
[2,2,2,[[1,2,1,1,0,0,0],[2,2,1,2,0,0,0],[2,1,0,0,1,0,0],[2,2,0,0,2,0,0],[1,2,0,1,1,0,0],[2,1,1,1,1,0,1]]],
[2,3,2,[[1,2,0,1,0,0,0],[2,3,1,2,0,0,0],[2,1,0,0,1,0,0],[2,2,0,0,2,0,0],[2,3,0,0,3,0,0],[1,3,1,1,2,1,0],[2,2,1,1,2,1,1],[1,3,0,1,1,0,0],[2,1,1,1,1,0,1]]],
[3,1,2,[[1,1,0,1,0,0,0],[2,1,1,2,0,0,0],[3,1,0,3,0,0,0],[2,1,0,0,1,0,0],[3,1,1,1,1,1,0]]],
[3,2,2,[[1,2,0,1,0,0,0],[2,1,1,2,0,0,0],[3,2,0,3,0,0,0],[2,1,0,0,1,0,0],[2,2,1,0,2,0,0],[2,2,0,1,2,1,0],[3,2,1,1,2,1,1],[3,1,1,1,1,0,0],[3,1,0,1,1,0,1]]],
[3,3,2,[[1,2,0,1,0,0,0],[2,2,1,2,0,0,0],[3,3,0,3,0,0,0],[2,1,0,0,1,0,0],[2,2,0,0,2,0,0],[2,3,1,0,3,0,0],[2,3,0,1,3,1,0],[3,3,1,1,3,1,1],[3,2,1,1,2,1,0],[3,2,0,1,2,1,1],[1,3,0,1,1,0,0],[2,1,1,1,1,0,1],[3,1,1,1,1,1,0],[3,1,0,1,1,1,1]]],
[1,1,3,[[1,1,1,1,0,0,0],[1,1,0,0,1,0,0]]],
[1,2,3,[[1,1,1,1,0,0,0],[1,1,0,0,1,0,0],[1,2,2,0,2,0,0],[1,2,1,1,1,2,0],[1,2,0,1,1,2,1]]],
[1,3,3,[[1,1,0,1,0,0,0],[1,2,2,0,2,0,0],[1,3,2,0,3,0,0],[1,2,1,1,1,1,0],[1,2,0,1,1,1,1],[1,3,1,1,1,2,0],[1,3,0,1,1,2,1]]],
[2,1,3,[[1,1,1,1,0,0,0],[2,1,1,2,0,0,0],[1,1,0,0,1,0,0],[2,1,2,1,1,2,0],[2,1,0,1,1,2,1]]],
[2,2,3,[[1,1,0,1,0,0,0],[2,2,2,2,0,0,0],[2,1,1,0,1,0,0],[1,2,1,0,2,0,0],[2,2,1,1,2,2,0],[2,2,0,1,2,2,1],[1,2,0,1,1,1,0],[2,1,2,1,1,1,1],[2,1,0,1,1,2,0]]],
[2,3,3,[[1,2,1,1,0,0,0],[2,2,2,2,0,0,0],[2,1,2,0,1,0,0],[1,2,0,0,2,0,0],[2,3,2,0,3,0,0],[2,3,1,1,3,2,0],[2,3,0,1,3,2,1],[2,2,1,1,2,2,0],[2,2,0,1,2,2,1],[1,3,1,1,1,0,0],[1,3,0,1,1,0,1],[2,1,1,1,1,1,0],[2,1,0,1,1,1,1]]],
[3,1,3,[[1,1,0,1,0,0,0],[2,1,2,2,0,0,0],[3,1,2,3,0,0,0],[2,1,1,0,1,0,0],[2,1,0,1,1,1,0],[3,1,1,1,1,1,1],[3,1,0,1,1,2,0]]],
[3,2,3,[[1,2,0,1,0,0,0],[2,1,2,2,0,0,0],[3,2,2,3,0,0,0],[2,1,1,0,1,0,0],[2,2,2,0,2,0,0],[2,2,1,1,2,1,0],[2,2,0,1,2,1,1],[3,2,1,1,2,2,0],[3,2,0,1,2,2,1],[2,1,0,1,1,0,0],[3,1,2,1,1,0,1],[3,1,1,1,1,1,0],[3,1,0,1,1,1,1]]],
[3,3,3,[[1,2,0,1,0,0,0],[2,2,2,2,0,0,0],[3,3,2,3,0,0,0],[2,1,1,0,1,0,0],[2,2,1,0,2,0,0],[2,3,2,0,3,0,0],[2,3,1,1,3,1,0],[2,3,0,1,3,1,1],[3,3,1,1,3,2,0],[3,3,0,1,3,2,1],[2,2,0,1,2,1,0],[3,2,2,1,2,1,1],[3,2,1,1,2,2,0],[3,2,0,1,2,2,1],[1,3,0,1,1,0,0],[2,1,2,1,1,0,1],[2,1,0,1,1,1,0],[3,1,2,1,1,1,1],[3,1,1,1,1,2,0],[3,1,0,1,1,2,1]]]
];
function bank(a,b,h){
 const A=(a-1)%3+1,B=(b-1)%3+1;
 const out=corners.find(([i,j,k])=>i===A&&j===B&&k===h)[3].slice();
 for(let i=A+1;i<=a;i+=3)for(let j=1;j<=B;j++)for(let t=0;t<h;t++){
  if(j===1&&t===0){for(let l=i;l<i+3;l++)out.push([l,j,t,l,0,0,0]);}
  else{out.push([i+1,j,t,i,j,t,0],[i+2,j,t,i,j,t,1]);}
 }
 for(let j=B+1;j<=b;j+=3)for(let i=1;i<=a;i++)for(let t=0;t<h;t++){
  if(i===1&&t===0){for(let l=j;l<j+3;l++)out.push([i,l,t,0,l,0,0]);}
  else{out.push([i,j+1,t,i,j,t,0],[i,j+2,t,i,j,t,1]);}
 }
 return out;
}
const mod=(a,p)=>(a%p+p)%p;
const mMod=(a,p)=>(a%p+p)%p;
function logs(p){const d=new Map();for(let a=1,j=0;!d.has(a);j++,a=a*2%p){d.set(a,[0,j]);d.set(p-a,[1,j]);}
 if(d.size!==p-1||d.get(1)[1]!==0||d.get(p-1)[0]!==1)throw Error("index");
 const P=BigInt(p);let z=1n;for(let j=0;j<(p-1)/2;j++)z=2n*z%(P*P);if(z===1n)throw Error("delayed");
 return d;}
for(const [p,q,c] of [[7,79,3],[71,239,7],[23,199,11]]){
 const h=(c-1)%3+1,L=[logs(p),logs(q)],bp=BigInt(p),bq=BigInt(q);
 for(let a=1;a<=8;a++)for(let b=1;b<=8;b++){
  const P=bp**BigInt(a),Q=bq**BigInt(b),pp=i=>bp**BigInt(a-i),qq=j=>bq**BigInt(b-j);
  const read=(x,o,m,F,t)=>{x=mod(x,m);if(!x)return [0,0,0];while(x%o===0n){x/=o;t--;}return [t,...F.get(Number(x%o))];};
  const used=new Set();
  function add(A,B,C){
   if(mod(A[0]+B[0]-C[0],P)||mod(A[1]+B[1]-C[1],Q))throw Error("sum");
   for(const [u,v] of [A,B,C]){
    const [i,s,x]=read(u,bp,P,L[0],a),[j,t,y]=read(v,bq,Q,L[1],b);
    const k=[i,j,i&&j?s^t:0,i&&j?mMod(y-x,c):0].join(",");
    if(!i&&!j||used.has(k))throw Error("repeated "+[p,q,a,b,k]);used.add(k);
   }
  }
  const half=(x,m)=>mod(x*((m+1n)/2n),m);
  for(let i=1;i<=a;i++)for(let j=1;j<=b;j++)for(let m=h+1;m<c;m+=3)for(const s of [1n,-1n]){
   const u=pp(i),v=s*(2n**BigInt(m))*qq(j);
   add([u,v],[u,-2n*v],[2n*u,-v]);
  }
  for(const [i,j,t,u,v,z,s] of bank(a,b,h)){
   const C=[u?pp(u):0n,v?(s?-1n:1n)*2n**BigInt(z)*qq(v):0n];
   if(i===u){
    const x=half(C[0],P),y=qq(j)*2n**BigInt(mMod(t-1,c));add([x,y],[x,C[1]-y],C);
   }else{
    const y=half(C[1],Q),x=pp(i)*2n**BigInt(mMod(z-1-t,c));add([x,y],[C[0]-x,y],C);
   }
  }
  if(used.size!==3*Math.floor((a+b+2*c*a*b)/3))throw Error("packing");
 }
}

```
