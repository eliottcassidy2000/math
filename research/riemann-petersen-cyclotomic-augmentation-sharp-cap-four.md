# Petersen’s one-clock augmentation obstruction

This tests a single prime cyclotomic clock ζ_q at its ramified place, in the spirit of the [K5 monomial construction](https://github.com/eliottcassidy2000/math/blob/682098d1421195bb6dc184045bb5e2b7512840e6/research/complete-graph-cyclotomic-mononomial-k5-k6.md). At the prime over q, every ζ_q^a becomes 1. Thus the signed number of monomials in a charge is already a required local read; the choice of exponents cannot repair its failure.

## A general obstruction to signed monomials

Let G be connected with at least three vertices and suppose deleting the two endpoints of any edge leaves a connected graph (for example any 3-connected graph). If every vertex charge is ±ζ_q^a with total zero and q>|V(G)|, balance in F_q forces the signed sum of the ±1 augmentations to be zero in Z. Both signs occur. Some edge joins opposite signs, so that two-vertex connected shore has augmentation zero, and its complement is connected by assumption. This bond is not a unit. For a signed-pair assignment (one root and its negative in each pair) both signs occur regardless of q, so that model fails at every prime clock. The argument says nothing against the K5 construction in which the balanced root is not constrained to have an augmentation ±1 lifted with integer balance.

## Exact Petersen cap for balanced integer augmentations

The minimum of max_v |c_v| over balanced integer assignments whose 191 bond sums are nonzero is 4. A certificate in outer pentagon then inner pentagram order, with matched spokes at the same index, is
```
(-4,-4,-3,4,-3, -3,1,4,4,4).
```
Enumerate root-free masks in the first nine vertices for which both induced shores are connected. There are 191. To exclude a cap C, give the first nine vertices nonzero integers of absolute value ≤C, rejecting any partial tuple as soon as a bond mask with no unassigned vertex vanishes. Assign the final vertex minus the total and check its cap. The full replay follows.

```js
const N=Array(10).fill(0);
function edge(i,j){N[i]|=1<<j;N[j]|=1<<i}
for(let i=0;i<5;i++){edge(i,(i+1)%5);edge(i,5+i);edge(5+i,5+(i+2)%5)}
function connected(m){let s=0,q=m&-m;while(q){const j=31-Math.clz32(q);s|=1<<j;q=(q|N[j])&m&~s}return s===m}
const B=[];for(let m=1;m<512;m++)if(connected(m)&&connected(1023^m))B.push(m);
if(B.length!==191)throw Error("bond count");
const ending=Array.from({length:9},()=>[]);
for(let m of B)ending[31-Math.clz32(m)].push(m);
const y=[];
function sum(m){let a=0;for(let i=0;i<9;i++)if(m>>i&1)a+=y[i];return a}
function search(j,s,C){
 if(j===9)return !!s&&Math.abs(s)<=C;
 if(Math.abs(s)>C*(10-j))return false;
 for(let a=-C;a<=C;a++)if(a){
   y[j]=a;if(ending[j].every(m=>sum(m))&&search(j+1,s+a,C))return true;
 }
 return false;
}
if(search(0,0,3))throw Error("cap 3");
const w=[-4,-4,-3,4,-3,-3,1,4,4,4];for(let i=0;i<9;i++)y[i]=w[i];
if(w.reduce((a,b)=>a+b)!==0||B.some(m=>!sum(m)))throw Error("cap 4");
```

In particular for q>30, if all ten Petersen vertex charges are sums of at most three signed qth roots, their integer augmentations have absolute value at most three, and balance mod q forces integer balance. A bond has augmentation 0 in Z, so is nonunit at the place over q. At least one vertex must use four or more signed terms in this large-clock regime. This cap is sharp at the integer augmentation layer only; nonzero balanced integer bond sums are not enough to construct cyclotomic units at all places. The distinction is the same as in the [primitive charge CRT theorem](https://github.com/eliottcassidy2000/math/blob/678dbdbaeefa8d63db427d135729f46bbf31b9be/research/riemann-graphic-charge-local-global-primitive-polynomial-crt.md): a specific comparison at one residue point is stricter than preserving a nonzero polynomial.
