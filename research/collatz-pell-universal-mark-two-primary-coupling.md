# A universal Pell exponent mark reduces to a two-primary choice

The [minimum-mark theorem](https://github.com/eliottcassidy2000/math/blob/028202c22cea2db6e1853a528a6fed77381c8986/research/collatz-linked-square-fibers-minimum-externally-marked-modulus.md) prices the repair of a *known* square-report fiber. The [isolated-clock census](https://github.com/eliottcassidy2000/math/blob/7ad139ec90af5d3fe9854fa549e2af5b1c3933e6/research/collatz-pell-bank-171-independent-isolated-reflections.md) gives mandatory factors of a mark chosen *before* the reports are known. A universal minimum for a mod-p reflection bank can be computed with no enumeration of the full joint period: enumerate only the depth of the 2-primary mark and use independent tests for the odd factors.

Take full periods d_i, and reflection centers b_i when present. Equality in row i means precisely Δ=f−e≡0 mod d_i, or Σ=e+f≡b_i mod d_i if the center exists. Let M be the lcm of the periods and any exact lane e,f≡a mod D. All exponents here are considered modulo M.

## Sparse witness lemma

If a pair has identical reports and survives a proposed 2-primary mark, any one of its differing odd primary coordinates can be retained while setting all other odd differences to zero. Keep Σ and the 2-primary data unchanged; on the selected odd prime keep Δ, and set Δ=0 on the other odd primary coordinates. Division by two recovers the new e,f on every odd coordinate. The lane still holds because Σ≡2a and the new Δ≡0 at each of its odd factors. Every row newly made diagonal stays legal, and every row still forced to reflect has its original center because Σ was preserved. If the original pair differs at 2 alone, it is already a witness with odd differences zero.

Thus the only possible coupling in a *minimal-support witness* is between one odd prime and the 2-primary direction. This is different from the signed components in a given fiber: those components can contain many odd-prime rows, but in searching across **all** fibers one is allowed to change the reports.

## Exact universal minimization

For each exponent t from 0 through v₂(M), require that witness differences be divisible by 2^t. If a 2-only nonzero witness survives, discard this t. Otherwise for each odd q|M let j_q be the largest v_q(Δ) among witnesses with only q allowed to differ on the odd side and with 2^t|Δ, ignoring witnesses with no q difference. If there is no such witness, put no q factor in the mark. The cheapest mark at this t is

    2^t times the product of q^(j_q+1) over the remaining odd primes.

Necessity follows because the witness attaining j_q cannot be caught by another odd prime or by the chosen 2-primary mark. Sufficiency follows from the sparse witness lemma. Minimize the displayed integer over all non-discarded t.

## Witness tests use only congruence compatibility

Test j from the lane depth to v_q(M)−1 at the selected odd q. Test a 2-adic depth i from max(t,v₂(D)) through v₂(M), with i=v₂(M) meaning no 2 difference; for a 2-only test omit q. For these specified depths, mark every row with v_q(d_i)>j or v₂(d_i)>i as forced to reflect. A row without a center then rejects the test. The only remaining requirements are the center congruences Σ≡b_i mod d_i from the forced rows and the lane congruence:

- For odd factors of D, require Σ≡2a mod the odd part of D.
- Put h=v₂(D). If i=h<v₂(M), require Σ≡2a+2^h mod 2^(h+1); otherwise require Σ≡2a mod 2^(h+1).

These are ordinary CRT compatibility tests (the last congruence can harmlessly use one more bit of a lift when h=v₂(M)). To see sufficiency, choose a compatible Σ. Choose odd differences independently to have the indicated valuation at q and zero elsewhere. Choose a 2-primary difference of depth i with the indicated residue modulo 2^(h+1); when i is the top depth choose zero. Then Σ−Δ is even and has residue 2a mod 2^(h+1), so e=(Σ−Δ)/2 and f=e+Δ may be chosen on the lane. The tested depth inequalities are exactly the forced-reflection conditions. Necessity follows by taking the Σ and Δ from a real witness. This algorithm uses only the period factors and centers; there is no search over M residues.

In particular a bank with only odd periods (and an odd lane) has fully prime-separable universal marks, not just prime-separable repairs of isolated examples. Even periods are the reason to retain the 2-primary choice. The theorem concerns exact mod-p readouts, not acceptance predicates of the width-84 veto, not a longer inverse-length exclusion, and not descent.


## Full-bank calculation through 30,000

For the lane e≡1 mod 3, the universal minimum has **858 decimal digits**, is odd, and contains **227 distinct prime factors**. The only powers above one are 7⁴ and 59². All 13 allowed two-primary mark depths give the same required odd part, so taking a power of 2 cannot buy a cheaper odd mark in this particular bank. The 171 isolated rows are therefore not the whole universal repair.

The full factorization and integer can be emitted by the following replay. The minimizer was independently compared to complete exponent enumeration and testing every divisor on 1,500 small abstract banks with periods at most 10, including odd and even lanes.

```js


const N=30000,P=new Uint8Array(N+1);P.fill(1,2);
for(let i=2;i*i<=N;i++)if(P[i])for(let j=i*i;j<=N;j+=i)P[j]=0;
const bank=[[5,2,null]];
for(let p=7;p<=N;p++)if(P[p]){
 let x=7%p,y=2,d=0,b=null;do{
 if(x===7%p&&y===p-2)b=d;
 const u=(49*x+120*y)%p;y=(20*x+49*y)%p;x=u;d++;
 }while(x!==7%p||y!==2);
 bank.push([p,d,b]);
}


const search=(bank,La,LD)=>{
const gc=(a,b)=>b?gc(b,a%b):a, vp=(n,q)=>{let j=0;while(n%q===0){n/=q;j++;}return j};
let T={};for(const [_,m] of [...bank,[0,LD]]){let x=m;for(let q=2;q*q<=x;q++)if(x%q===0){let j=0;while(x%q===0){x/=q;j++}T[q]=Math.max(T[q]??0,j)}if(x>1)T[x]=Math.max(T[x]??0,1);}
const h=vp(LD,2),u=T[2]??0,odd=LD/2**h;
const rows=bank.map(([_,d,b])=>[d,b,vp(d,2)]);
const D2=Array.from({length:u+1},(_,i)=>rows.filter(z=>z[2]>i));
const ok=(q,j,i,filter)=>{
 let r=[...D2[i],...filter,[odd,2*La],[2**(h+1),2*La+(i===h&&i<u?2**h:0)]];
 if(r.some(z=>z[1]===null))return false;
 for(let a=0;a<r.length;a++)for(let b=0;b<a;b++)if((r[a][1]-r[b][1])%gc(r[a][0],r[b][0]))return false;
 return true;
};
const valid=Array.from({length:u+1},(_,i)=>i>=h&&ok(null,0,i,[]));
const out=[];
for(let t=0;t<=u;t++){
 if(valid.some((v,i)=>v&&i>=t&&i<u))continue;
 let M=2n**BigInt(t),fs=t?[[2,t]]:[];
 for(let [q,e] of Object.entries(T)){
  q=+q;if(q===2)continue;
  for(let j=e-1;j>=vp(LD,q);j--){
   const filter=rows.filter(r=>r[0]%q**(j+1)===0);let yes=false;
   for(let i=Math.max(t,h);i<=u&&!yes;i++)if(valid[i])yes=ok(q,j,i,filter);
   if(yes){M*=BigInt(q)**BigInt(j+1);fs.push([q,j+1]);break;}
  }
 }
 out.push([t,M.toString(),fs]);
}
return out;
};
const results=search(bank,1,3);
const ans=results.reduce((a,b)=>BigInt(a[1])<BigInt(b[1])?a:b);
if(ans[0]!==0||ans[1].length!==858||ans[2].length!==227) throw Error("inventory");
console.log(JSON.stringify(ans));
```
