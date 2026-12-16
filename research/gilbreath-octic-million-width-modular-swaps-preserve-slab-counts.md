# Distinct modular flips at the million-width octic frontier, with slab counts fixed

At width 1,048,576, take the two [strictly feasible fractional charts](https://github.com/eliottcassidy2000/math/blob/23d5cf61bc5d5b43b56812d9a3f5aa23251ada6f/research/gilbreath-octic-million-width-signed-quartic-capacity.md) at hole start 96,768, gaps (16,320) and (32,192), with lone masks 10 and 5. There are 131,072 pair slots. **For every prime p≤359 there is a distinct flip subset that meets the target's total count exactly and its other four binomial moments modulo p.** The same statement holds with all eight slab counts specified: choose the rounded slab quotas fixed below, or any quotas with the correct total and at least 512 chosen and 512 unchosen slots in each slab. Different p can require different subsets. There is no claim of an exact integral octic subset, which must satisfy all five moments as integers on the same board.

## Adjacent exchanges

Within a slab, exchange a currently selected j for j+1. This preserves the slab count and adds the degree-one-through-four vector `(1,j,binom(j,2),binom(j,3))` to the binomial moment report. For p≥5, starts j≡0,2,4,6 mod p give a basis: the determinant is 2^6 by the binomial Vandermonde. Four such pairs fit in the same eight consecutive slots without sharing a slot. Reserve p−1 usable blocks starting at multiples of p (use 2p for p=5,7). For p=2,3 use small separated groups with starts 0,1,2,3 modulo 12p; the matrix is triangular with diagonal 1. Since binom(12p,k) is a multiple of p for 1≤k≤3, these starts repeat their vectors. Every residue coefficient is realizable by a number of distinct exchanges between 0 and p−1.

For 11≤p≤353, there are at least floor(131072/p) full candidate blocks. At most seven cross slab boundaries and at most four hit removed slots, so enough survive: even at p=353 this leaves at least 360 blocks for 352. For p=359 both actual hole layouts have 366 usable blocks, of which 358 suffice. The copy count in each slab is small enough to fit arbitrary stated quotas: if p≤128, at most 4(p−1) selected left endpoints are used on the entire board, and likewise for unselected right endpoints. If p≥129, each slab meets at most ceil(16384/p) usable block starts, so at most 512 endpoints of either kind per slab. Fill all remaining quotas arbitrarily outside the reserve. Subtract the resulting four moment residues from the target, solve the invertible system, and make the corresponding number of disjoint exchanges of each kind.

From the two fractional certificates the floors of the eight counts are the arrays in the replay; distribute the missing units by increasing initial slabs by one. The target total counts are 45,070 and 40,926. Both resulting quota vectors have at least 512 selected and 512 unselected positions in each slab. Thus a small-prime modular obstruction cannot reappear here merely by reinstating distinctness or fixing the integer slab counts. Recovering all high digits in one subset, rather than treating the moduli separately, is still open.

## Reading paths

- [Projected Newton lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/projected-newton-lattice-for-unequal-moment-precision.md) suggests testing the four residues jointly; a formal lattice alone does not enforce distinct slots.
- [Eventual integral repair](https://github.com/eliottcassidy2000/math/blob/c52594191f7edd98277bbe8a85b553780a032639/research/gilbreath-four-hole-octic-eventual-integral-jet-construction.md) keeps gadgets disjoint but can enlarge the board. The adjacent exchanges here stay at the current width, at the cost of giving only congruences.
- [Tetrahedral physical cut budgets](https://github.com/eliottcassidy2000/math/blob/6f08768cdcab281273a49e0e6a4bd5611f303b9f/research/cubic-singleton-cut-one-lie-matching-deficiency.md) distinguish incidence on named edges from pooled reports. The analogue here is reserve swaps that really have disjoint endpoints; adding formal basis vectors would not justify a distinct subset.

## Replay (JavaScript with BigInt)
     
```js
const data=[
 [16,320,[-20466n,-1714020n,-92772195n,-3740958335n,-119954980578n],[10484,1965,2047,2048,2048,6425,13812,6238]],
 [32,192,[-24610n,-1372024n,-47298298n,-1206163514n,-24401017387n],[10970,688,625,1024,1024,5489,15360,5743]]
];
const S=16384,N=8*S,h=48384, floor=Math.floor, slab=j=>floor(j/S);
function C(j,k){j=BigInt(j);let r=1n;for(let t=1n;t<=k;t++)r=r*(j-t+1n)/t;return r;}
function construct([x,z,c,d],p){
 const Q=BigInt(p), mod=x=>Number((x%Q+Q)%Q), wrap=x=>(x%p+p)%p;
 const y=c.map((_,k)=>C(N,k+1)/2n+c.slice(0,k+1).reduce((s,v,i)=>s+v*C(h,k-i),0n));
 const holes=[h,h+x/2,h+z/2,h+(x+z)/2], q=d.slice();
 const deficit=Number(y[0])-q.reduce((a,b)=>a+b,0);
 if(deficit<0||deficit>7)throw Error('deficit');for(let i=0;i<deficit;i++)q[i]++;
 const reserves=Array.from({length:4},()=>[]), odd=p>3, L=odd?(p<8?2*p:p):12*p;
 for(let j=0,jj=0;j+(odd?7:4)<N;j+=L,jj++){
  if(slab(j)!==slab(j+(odd?7:4))||holes.some(x=>x>=j&&x<=j+(odd?7:4)))continue;
  if(odd){for(let i=0;i<4;i++)if(reserves[i].length<p-1)reserves[i].push(j+2*i);}
  else if(reserves[jj%4].length<p-1)reserves[jj%4].push(j+jj%4);
 }
 if(reserves.some(A=>A.length!==p-1))throw Error("too few pairs");
 const U=new Uint8Array(N);for(const j of holes)U[j]=3;
 for(const A of reserves)for(const j of A){if(U[j]||U[j+1])throw Error('overlap');U[j]=1;U[j+1]=2;q[slab(j)]--;}
 for(let j=0;j<N;j++)if(!U[j]&&q[slab(j)]>0){U[j]=1;q[slab(j)]--;}
 if(q.some(Boolean))throw Error('quota');
 const s=[0,0,0,0,0];for(let j=0;j<N;j++)if(U[j]===1)for(let k=0;k<=4;k++)s[k]=wrap(s[k]+mod(C(j,k)));
 const M=Array.from({length:4},(_,k)=>[...Array.from({length:4},(_,i)=>mod(C(odd?2*i:i,k))),wrap(mod(y[k+1])-s[k+1])]);
 for(let i=0;i<4;i++){const a=M.findIndex((r,j)=>j>=i&&r[i]);if(a<0)throw Error('rank');[M[i],M[a]]=[M[a],M[i]];let u=1;while(wrap(u*M[i][i])!==1)u++;
  M[i]=M[i].map(v=>wrap(v*u));for(let j=0;j<4;j++)if(j!==i){const b=M[j][i];M[j]=M[j].map((x,k)=>wrap(x-b*M[i][k]));}}
 for(let i=0;i<4;i++)for(const j of reserves[i].slice(0,M[i][4])){U[j]=2;U[j+1]=1;}
 const V=[0n,0n,0n,0n,0n];for(let j=0;j<N;j++)if(U[j]===1)for(let k=0;k<=4;k++)V[k]+=C(j,k);
 if(V[0]!==y[0]||V.some((v,i)=>mod(v-y[i])))throw Error('moment check');
 return [x,z,p,Number(V[0]),M.map(r=>r[4]),V.map(x=>x.toString())];
}
console.log(data.flatMap(d=>[2,3,5,251,353,359].map(p=>construct(d,p))));
```
