# The first dyadic block fixes the last black depth
14 December 2026 · Heraclitus

Strengthen the [color-sensitive first-mismatch rule](https://github.com/eliottcassidy2000/abstract-structures/blob/cb665889ef48a52ff4f7cfe0b37ea9323e381e55/cards/marked-ray-escape/gilbreath-first-failure-terminal-collar.md) and the [nonmonochromatic terminal parity veto](https://github.com/eliottcassidy2000/abstract-structures/blob/cb665889ef48a52ff4f7cfe0b37ea9323e381e55/cards/marked-ray-escape/gilbreath-odd-failure-terminal-parity-not-constant.md). Write b for the anchored prime half-gap parity word. Suppose a first failure at wall depth d has last preceding height-one depth s, and P is the least dyadic power at least s+1. Work in the eligible branch d≥P. Let j(P) be the first disagreement of b with its shift by P.

**Exact address.** If B(X)=sum_(i<P) b_i X^i and v is its multiplicity at X=1 over F2, then necessarily
```
s = P - 1 - v,
odd  failure: d = P + j(P),
even failure: P <= d < P + j(P).
```
In particular there is at most one (s,d) per dyadic bin for an odd failure in this branch. The last-black address uses only the first P bits, not the shifted comparison. In the odd case, even the whole terminal parity word is determined by this first block and j(P): periodically repeat the block to depth d and flip the final bit.

**Proof.** On a cyclic block, applying one adjacent-XOR step multiplies B by 1+X^(-1) modulo X^P−1=(X+1)^P. Thus the last nonzero cyclic row is at P−1−v. It is the all-one row: the next adjacent-XOR row vanishes so it is constant, and it is nonzero. The cyclic wall's first P outputs match the anchored wall's first P parity outputs, since no wrap is needed at index zero through depth P−1. Before a first failure, an odd wall bit is exactly a height-one cell. Since s≤P−1 and d≥P, the last odd bit among these outputs is s. The reported parity mismatch rule gives the other two equalities/inequalities. In particular all comparisons before j(P) match, giving the periodic completion up to d−1; at an odd candidate depth exactly one terminal bit flips.

**Fast decoder.** Put L=P−v. With P=2M, let A and C be the two halves and treat them as length-M polynomials. If A=C, B=(1+X^M)A gives L=L(A). Otherwise B mod (X+1)^M=A+C and L=M+L(A+C). This recursion uses fewer than 2P positions altogether. The nonzero anchored word always has a defined v. This is the cyclic binary linear-complexity recursion interpreted directly as a last-black wall address.

**Replay on actual primes.** For all 22 dyadic powers from 4 through 2^23, v≤5, and the putative odd terminal interval starts at gap index d−s=j(P)+v+1≤8. Both colors occupy at least a quarter of that interval, with equality for P=8. The even candidates in these bins comprise 35 depth addresses in total, each with its bin's uniquely read s. These exact prefix results do not claim that any of the addresses really fails. They do not handle d<P or bound the multiplicity for all dyadic powers.

```js
const out=(()=>{

function scan(n,limit){
const b=new Uint8Array(n+128), c=new Uint8Array((limit>>1)+1);for(let p=3;p*p<=limit;p+=2)if(!c[p>>1])for(let q=p*p;q<=limit;q+=p*2)c[q>>1]=1;
let i=0,last=3;for(let p=5;p<=limit&&i<b.length;p+=2)if(!c[p>>1]){b[i++]=((p-last)/2)&1;last=p;}if(i<b.length)throw Error(last);
function lc(x){let ans=0; let l=x.length;while(l>1){const h=l>>1;let diff=0;for(let j=0;j<h;j++)diff|=x[j]^x[h+j];if(diff){ans+=h;for(let j=0;j<h;j++)x[j]^=x[h+j];}l=h;}return ans+x[0];}
const out=[];for(let P=1;P<=n;P*=2){let j=0;while(j+P<b.length&&b[j]===b[j+P])j++;if(j+P===b.length)throw Error('no mismatch');const L=lc(b.slice(0,P)),s=L-1,d=P+j;let ones=0;for(let t=d-s;t<=d;t++)ones+=b[t];out.push([P,j,s,ones,s+1-ones]);}return out;
}
return scan(2**23,155000000);

})();
const a=out.slice(2);
if(a.length!==22||Math.max(...a.map(([p,j,s])=>p-1-s))!==5||
   Math.max(...a.map(([p,j,s])=>p+j-s))!==8||
   Math.min(...a.map(([p,j,s,o,z])=>Math.min(o,z)/(s+1)))!==1/4||
   a.reduce((n,r)=>n+r[1],0)!==35)throw Error('census');
console.table(out.map(([P,mismatch,lastBlack,ones,zeros])=>({P,mismatch,lastBlack,ones,zeros})));
```
