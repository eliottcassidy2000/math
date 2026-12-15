# Noisy Arf-sign reads: fixed banks are exactly linear codes

Start with the [subfield trace query result](https://github.com/eliottcassidy2000/math/blob/f990e39196030a12e74a72b68a27e3dc0f1a5c2c/research/arf-sign-subfield-query-exact-budgets.md). Over the read field F_q of characteristic two, with U symplectic pairs and one possible active radical coordinate (δ in {0,1}), put D=2U+δ. If the old polar rank was 2u over an extension of degree d, then U=ud, not u, while δ does not multiply. The model allows arbitrary named linear queries after unsquaring the relative trace. Discard the radical directions on which the sign is constant. For D=0 no reads are needed.

**Fixed banks with e wrong scalar replies and s flagged erasures are exactly the linear-code length problem:** the optimum is the shortest linear q-ary code of dimension D and distance at least k=2e+s+1. In particular one erasure costs exactly D+1, and either one wrong reply or two erasures costs D+r, where r is the least integer such that
```
(q^r−1)/(q−1) ≥ D+r.
```
This is a projective-point condition on parity-check columns, not the line-hitting condition of the [universal Gilbreath view bank](https://github.com/eliottcassidy2000/math/blob/53b38aa95a61638a0075e0e0cdad82ebd481cca7/research/gilbreath-line-kernel-distinct-bank-maximal-arc-rigidity.md).

## Why asking only for the sign cannot improve a fixed bank

Restrict a bank to a D-dimensional complement of the invisible parameter directions. A vector difference outside the polar radical reverses the sign for some base point, because its derivative is a nonzero linear functional followed by a surjective absolute trace. A difference in the remaining radical may have trace zero if q>2, but some nonzero field multiple reverses the sign. Every nonzero multiple gives exactly the same support of differences on a **linear** read bank. So if a nonzero codeword has weight below k (including a nontrivial kernel vector), two opposite signs can agree under allowed faults: erase up to s discordant coordinates and split the remainder into lists of at most e. Conversely a distance-k linear code can recover the complete visible parameter and hence its sign, ignoring invisible coordinates. Thus the lower bound uses no reconstruction requirement that was not in the original task.

For one erasure, one parity check is enough and dimension forces its price. For distance three, the parity-check matrix must have nonzero columns in distinct projective directions, since one zero column gives distance one and proportional columns give distance two. Conversely take D+r distinct directions including a basis of F_q^r as columns. Its nullspace gives the required code.

## Feedback: exact erasures and small exact one-lie cases

For erasures alone, the exact adaptive budget is U+1+s for a nonconstant sign. Ignore flagged replies for the upper bound; for the lower bound the adversary erases the first s replies and the remaining procedure must meet the honest lower bound of the source. This does not extend by simply adding e for unflagged errors.

With one unknown wrong reply and U≥1, an adaptive upper bound is
```
U+1 + max(3,1+ceil(log_q(U+1))).
```
Read the U first entries of the symplectic pairs and their sum. If the checksum agrees, these entries are true and the final sign is a linear read (followed by trace and known correction); obtain it by up to three reports. If it disagrees, the lie is spent, its additive magnitude is known, and the possible first-entry vectors are the reported vector and its U one-coordinate corrections. Any q-ary labels can be assigned to these U+1 candidates with one linear functional up to a common constant. Thus ceil(log_q(U+1)) honest queries identify the correct vector and one more evaluates the sign.

A second adaptive bound is **D+2**, for *any* Boolean function of D field coordinates with one bad reply. Ask all D coordinates and their sum. A nonzero checksum both spends the lie and gives its value if an individual coordinate was wrong. The D+1 candidates are thus the reported vector and a fixed nonzero multiple of each coordinate direction from it. They are affinely independent, so one affine functional can label them by the desired zero/one output. Its constant is known and requires no query. A zero checksum already recovers all coordinates. Take the better of the two upper bounds for the Arf sign; in particular the D+2 argument gives the four- and five-read one-pair strategies directly.

For binary reads the exact adaptive one-lie budgets from the recurrence below are 3 for (U,δ)=(0,1), 4 and 5 for (1,0),(1,1), and 6 in both two-pair cases. The corresponding fixed budgets are 3,5,6,7,9. The recursion exhausts all linear queries, including repeats and queries whose next choice depends on the reported bit. These finite cases are not a general adaptive formula.

```js
function find(u,z,maxQ=12){
 const D=2*u+z,n=1<<D,full=(1n<<BigInt(n))-1n, a=Array(n).fill(0n);let pos=0n;
 function parity(i){let t=0;while(i){i&=i-1;t^=1;}return t;}
 for(let i=0;i<n;i++){let v=z?(i>>(D-1)&1):0;for(let j=0;j<u;j++)v^=(i>>(2*j)&1)&(i>>(2*j+1)&1);
  const bit=1n<<BigInt(i);if(v)pos|=bit;for(let j=1;j<n;j++)if(parity(i&j))a[j]|=bit;}
 function solve(R){let visits=0;const memo=new Map();
 function go(U,S,r){const C=U|S;if(!(C&pos)||!(C&(full^pos)))return true;if(!r)return false;
  const key=U.toString(36)+":"+S.toString(36)+":"+r;if(memo.has(key))return memo.get(key);visits++;
  for(let i=1;i<n;i++){const P=a[i],Q=full^P;
   if(go(U&Q,(S&Q)|(U&P),r-1)&&go(U&P,(S&P)|(U&Q),r-1)){memo.set(key,true);return true;}}
  memo.set(key,false);return false;}
 return [go(full,0n,R),visits];}
 for(let r=u+1;r<=maxQ;r++){const [yes,vis]=solve(r);if(yes)return {u,z,r,vis};}
 return null;
}
const tests=[[0,1,3],[1,0,4],[1,1,5],[2,0,6],[2,1,6]];
for(const [u,z,r] of tests)if(find(u,z).r!==r)throw Error([u,z]);
console.log(tests);
```
