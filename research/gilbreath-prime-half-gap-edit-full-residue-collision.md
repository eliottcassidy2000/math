# A full residue triangle still misses the first unsigned zero in actual prime windows

Extend the [parity relocation examples](https://github.com/eliottcassidy2000/abstract-structures/blob/a42e4464e40008339d8157fc6c04c010519200c2/abstract-concepts/gilbreath-prime-half-gap-relocation-unsigned-first-zero.md). Even knowing **every unsigned cell modulo 8 or modulo 12**, along with the complete input multiset, does not determine the first left zero. All examples below are half-gap tapes from consecutive odd primes, including the unedited base. Let depth 0 mean the input.

| Modulus and edit | Base tape | Edit at index 1 | Same edit at the last index | First zero depths |
|---|---|---|---|---|
| 4 | (3,5,15,13,5) | (3,9,15,13,5) | (3,5,15,13,9) | 2, 3 |
| 8 | (3,4,2,3,3,4) | (3,12,2,3,3,4) | (3,4,2,3,3,12) | 4, 3 |
| 12 | (4,8,1,5,4,8) | (4,20,1,5,4,8) | (4,8,1,5,4,20) | 4, 3 |

The mod-4 witness uses the minimum possible five gaps for this interior-edit setup: two distinct first hits strictly after index 1 have larger depth at least 3, and the far edit must be later still. No minimum is asserted for the other moduli. Every pair has equal span because the early and late entries swap. For the mod-12 pair the leading columns are (4,16,3,12,0,12) and (4,4,3,0,0,12). In particular even both the mod-3 and mod-4 layers read together fail to distinguish these first hits.

## Why this is not just Rule 90

For modulus 2 the signed and unsigned updates agree automatically. For general m, two signed differences d,e with d≡e mod m give the same unsigned residue if they have the same sign; if they have opposite signs this holds exactly when 2d≡0 mod m. This supplies a cell-by-cell diagnostic wherever the unsigned residue tapes have agreed up to that depth. It also explains why tracking just the input residues does not justify the conclusion for m>2. The replay checks the entire *unsigned* triangle, including the hidden sign crossings. It separately verifies consecutiveness by testing every integer in every listed prime interval.

```js
const data=[[4,[7538887,7538893,7538903,7538933,7538959,7538969],[2518823,2518829,2518847,2518877,2518903,2518913],[8252551,8252557,8252567,8252597,8252623,8252641]],[8,[12473,12479,12487,12491,12497,12503,12511],[14838247,14838253,14838277,14838281,14838287,14838293,14838301],[12644183,12644189,12644197,12644201,12644207,12644213,12644237]],[12,[4812053,4812061,4812077,4812079,4812089,4812097,4812113],[22076843,22076851,22076891,22076893,22076903,22076911,22076927],[15340643,15340651,15340667,15340669,15340679,15340687,15340727]]];
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++) if(n%d===0)return false;return true;};
const half=P=>{const actual=[];for(let p=P[0];p<=P.at(-1);p++)if(prime(p))actual.push(p);
 if(actual.join()!==P.join())throw Error('not consecutive');
 return P.slice(1).map((p,i)=>(p-P[i])/2);
};
const tri=x=>{const out=[x];while(x.length>1){x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));out.push(x);}return out;};
for(const [m,...windows] of data){
 const [base,A,B]=windows.map(half), j=base.length-1;
 if(base[1]!==base[j])throw Error('not a swap');
 if(A.some((x,k)=>x-base[k]!==m*+(k===1))||B.some((x,k)=>x-base[k]!==m*+(k===j)))throw Error('wrong move');
 const U=tri(A),V=tri(B);
 if(U.some((r,d)=>r.some((x,k)=>(x-V[d][k])%m!==0)))throw Error('residue mismatch');
 const h=U.findIndex(r=>r[0]===0),k=V.findIndex(r=>r[0]===0);
 if(Math.min(h,k)<=1||Math.max(h,k)>=j||h===k)throw Error('first-hit depth');
 console.log({m,h,k,A,B,leadA:U.map(r=>r[0]),leadB:V.map(r=>r[0])});
}
```

This is an obstruction for local observations of odd-prime windows; it does not give a failure on the leading prime-2 boundary or rule out an argument that uses additional size data.
