# Exact lattice coordinates and height for the bit-reversed difference chamber

This tests the unrestricted version of [Littlewood's nested height question](https://github.com/eliottcassidy2000/math/commit/2dcc2713227f7dc11fb867a3b8bfe59edc24aece): here the gaps are arbitrary positive integers, not products of successive scale factors. For powers of two through 512 the entire chamber, including its integer points, has a single positive orthant chart. At width 512 the exact minimum height is 74,555,322 (27 bits), compared with 46 bits for Littlewood's multiplicative width-512 tape. These are full strict chambers before the separate endpoint edits for a switch, not minimum heights of edited switch witnesses.

## Chart and finite certificate

Write x[t,i] for row t of the absolute-difference triangle, with row zero of length N. Let s(t,i) denote the prescribed sign of x[t,i+1] minus x[t,i]. The strict bit-reversed signature obeys

    s(2r,2i)=+1,            s(2r,2i+1)=-1,
    s(2r+1,2i)=-s(r,i),     s(2r+1,2i+1)=s(r,i).

Indeed Littlewood's even row interleaves a_i,c a_i; the next row interleaves (c−1)a_i,c a_i−a_(i+1). Differencing these two adjacent types yields the two odd-row signs. The only inequalities needed are strict positivity of the input and all differences. Work formally with signed linear differences x[t+1,i]=s(t,i)(x[t,i+1]−x[t,i]); the signature really holds whenever all coordinates of the solved triangle are positive.

At row t mark p(t) by repeatedly clearing the highest set bit of t until the result is less than N−t. Set y_t=x[t,p(t)]. The inverse over the integers simply sets

    P_0=0,   P_(i+1)=P_i+s(t,i)x[t+1,i],
    x[t,i]=y_t+P_i−P_(p(t)).

This bijection of integer lattices (hence unimodular) works algebraically for arbitrary fixed signs and in-range pivots. To test whether y_t>0 is also sufficient for the strict chamber, take each unit vector y=e_k. Its column is a zero triangle above time k (rows t>k), an all-one row at t=k, and the displayed recurrence down to row zero. Check nonnegativity of every entry in each column. When it holds, all y>0 yield strict positivity since the column k=t of each row t is identically one. Conversely all strict witnesses have y>0. In particular the marked position is a row minimum: its own row equals y_t there and is at least y_t elsewhere.

For width 2^m, the last entry of row zero is a maximum for the chamber. At row zero odd positions exceed incident even positions. The odd subrail itself is a smaller bit-reversed chamber: its signed ordinary distance recursion can be read at odd positions on even rows, because the prescribed neighboring signs give precisely the absolute difference of successive odd entries after two steps. Accordingly the assertion follows by induction on m. (Equivalently for these finite widths one can also check every coefficient of the last entry dominates the matching coefficient of each other entry.)

Let w_k be the last entry of the unit column e_k. The finite replay checks w_k>0. Consequently the unique minimum-height witness takes y_t=1 for all t, is coordinatewise minimal, and has height H_N=sum w_k. The exact generating function of height over all strict positive integer tapes is z^(H_N) times the product of (1−z^(w_k))^(-1). For *any* raw gap residue vector mod q, apply the signed linear pivot map modulo q and take the least positive representative of each resulting y residue. This gives the exact minimum height in that residue class. The sharp worst class costs qH_N (attained at zero); CRT supplies the joint class for coprime moduli. This does not enforce consecutive primality, and it imposes no particular residue pattern on the switch edits.

| Width | Unrestricted minimum height | Largest w_k |
|---:|---:|---:|
| 2 | 2 | 1 |
| 4 | 5 | 2 |
| 8 | 16 | 4 |
| 16 | 69 | 16 |
| 32 | 430 | 84 |
| 64 | 4137 | 680 |
| 128 | 64436 | 10816 |
| 256 | 1676353 | 274856 |
| 512 | 74555322 | 11622976 |

For example width eight has minimum tape (1,4,3,11,2,7,5,16) and height weights (1,1,2,1,4,2,4,1).

## Reproduction (BigInt JavaScript)

```js
function s(t,i) {
  let z=1;
  while(t&1) { z*=i&1?1:-1; t>>=1; i>>=1; }
  return BigInt(z*(i&1?-1:1));
}
let checked=0;
for(let m=1;m<=9;m++) {
  const n=1<<m;
  const p=Array.from({length:n},(_,t)=>{
    let j=t;
    while(j>=n-t) j^=1<<Math.floor(Math.log2(j));
    return j;
  });
  const sig=p.map((_,t)=>Array.from({length:n-t-1},(_,i)=>s(t,i)));
  let H=0n, maxWeight=0n;
  for(let k=0;k<n;k++) {
    let a=Array(n-k).fill(1n);
    for(let t=k-1;t>=0;t--) {
      const b=[0n];
      for(let i=0;i<a.length;i++) b.push(b[i]+sig[t][i]*a[i]);
      a=b.map(v=>v-b[p[t]]);
      for(const x of a) {
        if(x<0n) throw Error([n,t,k]);
        checked++;
      }
    }
    const w=a.at(-1);
    if(w<=0n || a.some(x=>x>w)) throw Error([n,k,"weight"]);
    H+=w;
    if(w>maxWeight) maxWeight=w;
  }
  console.log(n,String(H),String(maxWeight));
}
console.log(checked); // 51130222
```

All-width nonnegativity of this specific inverse remains open here. It would turn this certificate into a uniform recurrence for the optimal heights, which could then address whether quasipolynomial growth is required even without the multiplicative ansatz. Neither that growth lower bound nor Gilbreath for prime gaps follows from the checked sizes.
