# Exact parity padding and odd guard load for base-eight fold palettes

Use [Kaczynski's common-edge Pascal screen](https://github.com/eliottcassidy2000/math/commit/9fcb585b6c260352a0c11a5aeff6eccbcff4e4e4) and the [palindromic suffix criterion](https://github.com/eliottcassidy2000/abstract-structures/commit/9efc5714bea0d06f9c358b56825a6bbd5bea7c4a). They separate realizability of driver parities from actual integer or prime-gap realization. Here we compute exact minimum parity lengths and how many odd guards are *forced at that minimum*, not just a linear lower bound.

Let a supplied driver word of length t=d+s have its only odd driver at depth d>0. The base-eight interlaced and descending orders correspond to s=2,3 respectively. The first t top-row parities are r_i=binom(i,d) modulo 2, by Pascal inversion. For any parity prefix of length t, a palindrome of length n in [t,2t] can extend it exactly when its last 2t−n positions are themselves palindromic. At the least n the palindrome is unique: every reflection orbit already contains a prescribed prefix position. More generally, the number of parity completions at any feasible n is 2^max(0,ceil(n/2)−t), counting unmarked reflection orbits. These are also the numbers of feasible common-driver parity words because Pascal inversion is bijective.

Write Q(a)=2^(bitlength(a)−popcount(a)) for a>0. Here N is the total completed length; subtract t for the number of added drivers, and subtract **one** from the last column for the number of odd additions.

| supplied tail | condition | N | total odd driver count at minimum |
|---|---|---:|---:|
| s=2 | d odd | 2d+1 | Q(d) |
| s=2 | d even | 2d+2 | Q(d+1) |
| s=3 | d ≡ 0 mod 4 | 2d+3 | 2 Q(d/4) |
| s=3 | d ≡ 1 mod 4 | 2d+3 | Q(d+2) |
| s=3 | d ≡ 2 mod 4 | 2d+2 | Q(d+1) |
| s=3 | d ≡ 3 mod 4 | 2d+1 | Q(d) |

**Local suffix proof.** The initial d bits of the top row are zero. For s=2 the next two are 10 or 11 (d odd or even); their longest palindromic suffixes including the preceding zeros are 010 or 11. For s=3 the corresponding tails are 111,101,110,100 in residues 0,1,2,3. The longest available palindromic suffixes are respectively 111,101,0110,00100. The table assumes d>0, making the needed initial zeros available.

**Guard count proof.** The shortest palindrome has just a central one, two contiguous central ones, 101 centrally, or three contiguous central ones. For the first three shapes, Pascal inversion gives the driver bit at j as respectively binom(j,d), binom(j+1,d+1), or binom(j+2,d+2), modulo 2. By Lucas this tests whether the index on top is a supermask of a=d,d+1,d+2 respectively. In each case that index runs through all integers from a to 2a, ignoring smaller indices that contribute zero. These are exactly the Q(a) supermasks with the same leading bit as a: including the next higher bit would require at least 2^bitlength(a)+a>2a. For three contiguous ones d=4v with v>0. Writing j=4u+r, the parity from the three columns is nonzero exactly when u is a supermask of v and r is 0 or 3. The endpoint j=8v+2 omits r=3 only at u=2v, which is not a supermask of v since shifting loses the lowest set bit. Hence there are 2Q(v) odd drivers.

In particular both families need linear padding even when odd guards are allowed. The odd guard burden itself depends on the binary address: it can vanish at some depths, but at d=4v with s=3 and v a power of two it is 2v−1. This shows exactly what is lost if one tracks only the number of appended positions. It does not lift the specified integer amplitudes, produce any prime packet, or say what inverse-fibre geometry survives actual completion. If only driver parity is prescribed, literal palindrome bits plus an even constant give a positive palindromic integer row.

Replay verifies 1,024 cases by finding a palindrome directly and taking successive XOR differences.

```js
function bits(n){return n.toString(2).length;}
function count(n){return n.toString(2).split('1').length-1;}
function scale(a){return a===0?1:2**(bits(a)-count(a));}
function expected(d,s){
 if(s===2)return d%2?[2*d+1,scale(d)]:[2*d+2,scale(d+1)];
 return [[2*d+3,d===0?1:2*scale(d/4)],[2*d+3,scale(d+2)],[2*d+2,scale(d+1)],[2*d+1,scale(d)]][d%4];
}
let verified=0;
for(let d=1;d<=512;d++)for(let s=2;s<=3;s++){
 const t=d+s,p=Array.from({length:t},(_,i)=>(i&d)===d?1:0);
 let best=0;for(let i=0;i<t;i++){const q=p.slice(i);if(q.every((v,j)=>v===q[q.length-j-1])){best=q.length;break;}}
 const row=p.concat(p.slice(0,t-best).reverse()), n=row.length;
 const out=[];let a=row;
 while(a.length){out.push(a[0]); a=a.slice(1).map((v,j)=>v^a[j]);}
 const [m,odd]=expected(d,s);
 // at d=1,s=3 the formula still applies; for s=2 and d>=1 no special case.
 if(n!==m||out.reduce((u,v)=>u+v,0)!==odd||out.slice(0,t).some((v,i)=>v!==+(i===d)))throw Error([d,s,m,n,odd,out]);
 verified++;
}
console.log(verified);
```
