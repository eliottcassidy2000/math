# A Paley read of the 14-odd cooling clock, with sharp error budgets

At the [first possible odd modulus, 8191](https://github.com/eliottcassidy2000/math/blob/05f157b4b874a0144884ef3621fdf23ce01f4a0a/research/collatz-fourteen-odd-cooling-first-odd-modulus-8191.md), one bit of the seed identifies whether the repair has two or three halvings, without naming the Pell ray. Read the sign of the quadratic character χ(n−141): it is −1 for two, +1 for three. Of the 8191 shifts, exactly 60 work in either polarity, 30 in each. The least nonnegative working shift is 141. An independent length-31 computation uses [the same kind of query for a different mark](https://github.com/eliottcassidy2000/math/blob/52c87ecc2727e9e3b590e7baf724247729a154b9/research/collatz-length31-first-odd-parity-resolver-131071.md); there the exponent parity reverses if orientation is forgotten. The present cooling label survives orientation reversal.

## Fault tolerance costs three bits, but four bits lower the shift cap

Use distinct addresses a in [0,H] and read χ(n−a) modulo 8191. Exclude addresses equal to any of the eight possible seed residues, so every physical reading is binary. With at most one arbitrary flipped bit and no rereads:

| Reads available | Least achievable H | An optimal bank |
|---:|---:|:---|
| 1–2 | impossible | |
| 3 | 230 | 141, 173, 230 |
| 4 | 60 | 6, 15, 23, 60 |
| 5 | 23 | 3, 6, 15, 19, 23 |
| 6 or more | 12 | 1, 2, 4, 6, 9, 12 |

The decoder needs the cooling label, not the exact seed. Let L={4415,5022,3518,5919} and R={220,1026,217,1029} be the two labels. A bank corrects one error exactly when all 16 cross-label pairs are at Hamming distance at least three: their radius-one balls are then disjoint across labels, while overlap within a label does not matter. Each address supplies a 16-bit mask of the pairs it separates. With three addresses all three must cover the whole mask. With four and five, the replay enumerates the masks at the claimed cap and at one less. Even all addresses through 11 fail on some pair, giving the uniform lower bound for any number of reads. Use “at most” reads, so the table's final row does not require padding beyond its six witnesses.

Since 8191 is 3 mod 4, χ(n−a)=+1 is exactly the arc a→n in the Paley tournament. We are selecting auxiliary vertices such that their adjacency words separate the two named seed sets with distance three. This is a literal tournament dictionary, not just shared numerology. The [archive's shared-root card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-shared-root-phase-rank.md) is why both families are tested with one calibration, not separately. The [Pell reflection card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pell-short-reflection-relations-and-disjoint-dyadic-banks.md) suggests separating orientation from the real label. The [Berggren/Petersen card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/berggren-tetrahedron-and-pentagonal-rule90-gluing.md) suggests testing whether a shared binary shadow loses the marked distinction. Here it need not.

This is redundant measurement against *bit flips*, not independent prime information and not a descent certificate. The next question is whether combining a low-address bank with a sliding dyadic register removes any real continuation states or simply supplies a robust cooling label.

```js
const p=8191,L=[4415,5022,3518,5919],R=[220,1026,217,1029];
const ch=new Int8Array(p).fill(-1);ch[0]=0;
for(let i=1;i<p;i++)ch[i*i%p]=1;
const s=(x,a)=>ch[(x-a+p)%p], all=65535;
const masks=Array.from({length:p},(_,a)=>{
 if([...L,...R].includes(a))return 0;
 let m=0;L.forEach((x,i)=>R.forEach((y,j)=>{if(s(x,a)!==s(y,a))m|=1<<(4*i+j)}));return m;
});
const good=masks.flatMap((m,i)=>m===all?[i]:[]);
if(good.length!==60||good.slice(0,3).join()!=='141,173,230'||good.filter(a=>s(L[0],a)===1).length!==30||s(L[0],141)!==-1)throw Error('single shift');
function test(J){let a=0,b=0,c=0;for(const j of J){const m=masks[j];c|=b&m;b|=a&m;a|=m;}return c===all;}
function some(H,k,J=[],a=0){if(!k)return test(J);
 for(let j=a;j<=H-k+1;j++)if(some(H,k-1,[...J,j],j+1))return true;
 return false;
}
for(const [H,J] of [[60,[6,15,23,60]],[23,[3,6,15,19,23]],[12,[1,2,4,6,9,12]]])
 if(!test(J)||some(H-1,J.length))throw Error('cap '+H);
if(test(Array.from({length:12},(_,i)=>i)))throw Error('unlimited lower bound');
```
