# Mod 16 as a switching syndrome; three distinct four-port laws
2026-12-12 · Fermat

Continue the [mod-4 / mod-8 strip](https://github.com/eliottcassidy2000/math/commit/e00e033c882b421429116afd07865325b603b325). This is about the normalized odd kernel, not the higher dyadic threshold for recovering every entry of a regular tournament's adjacency by fourth traces.

## General switching syndrome

Fix an odd core S with normalized kernel w and even ports D with cross U. After passing mod 4 set C=(UD^(-1)U^T)/4 over Z_2. Suppose the mod-8 return passes, i.e. Cw=0 mod 2. Switch the old tournament only at a set of named vertices: its kernel becomes diag(−1)^x w up to overall sign (the sign chosen for normalization does not matter). U and D stay fixed. Mod 16 the old kernel survives iff
`(C mod 2) x = Cw/2 mod 2.`
Indeed the switched vector is w−2 diag(w)x and w is odd. Thus the port form determines the linear syndrome map; the old kernel determines the syndrome. Its coset in coker(C mod 2) is the obstruction, unchanged if the starting core was replaced by one of its switches. Conditional on fixed ports and a uniform switching of old labels, the fraction passing is either zero or exactly 2^(-rank(C mod 2)). Fixing the normalization sign does not change the rank: the all-ones switch is in the kernel. This distinguishes the number of independent tests from the number of individual bits read.

## Balanced four-port closed form

Use three representatives R0=(++−−), R1=(+−+−), R2=(+−−+). Let T_i be the sum of w_j multiplied by the whole-row sign over the sites of type i. Let M be the 3 by 3 alternating matrix Pf(D) times the contraction on the three representatives divided by four. From the inverse calculation its upper entries for port upper edges a,b,c,d,e,f are
`(-a-b+e+f)/2, (a+c-d+f)/2, (-b-c-d-e)/2.`
The mod-16 return asks that (MT)_i vanish mod 4 at every occupied type. In the following distribution select the old-to-new rows independently and uniformly from the six balanced rows, for **any fixed old core**. Equivalently the type labels are i.i.d. uniform in three options, and given types every nonempty T_i is independent uniform at its two mod-4 values of that type's population parity (one free row sign toggles the second digit). The same law results from independently switching the old kernel at fixed types. No additional all-board regularity constraint is imposed.

The sorted absolute upper coefficients, their multiplicities across the 64 labeled D, and their survival probabilities for odd n are:
* 001 (24 D): (3^n + 28·2^n − 11)/(16·3^n).
* 012 (24 D): (3^n + 12·2^n + 21)/(16·3^n).
* 111 (16 D): (3^n + 45)/(16·3^n).

Proof of classification: for a,b,c,d,e,f=±1 evaluate the three two-bit coefficient formulas, as the 64-case integer replay below does. Proof of counts:
* 001: call the odd edge AB. When either endpoint is absent the return is exact (2·2^n−1 type lists). When both endpoints occur it requires both populations even and T_A=T_B=0 mod 4, independently with probability 1/4. The number of type lists where both populations are even and positive is (3^n+1)/4−2^n+1 by parity filters and inclusion–exclusion.
* 012: name the odd edge AB, the even nonzero edge AC. If A is absent there is exact return (2^n lists). If B is absent and A,C are both present there is failure, since their populations sum to odd n, whereas the weight-two interaction requires both even. All-A passes exactly. If A,B are both present their populations must be even; then the equations force one specified mod-4 sum at A and one at B. The even interaction shifts the latter by 2 but does not change the 1/4 probability. Use the same positive-even count as for 001.
* 111: exactly one occupied type passes automatically (three lists); otherwise mod 8 already requires all three positive populations odd. There are (3^n−3)/4 such lists. The three-by-three weighted alternating matrix has a one-dimensional kernel over Z/4 (a unit two-by-two pivot); its two odd vectors among eight equiprobable odd aggregate triples give probability 1/4.

At n=3 the rates are 5/9, 1/3, 1/6. At mod 8 the first two port classes had identical rates at *every* odd n. Thus the next bit separates two port boards that no previous retention-rate experiment distinguished. All three tend to 1/16, with different finite corrections. Fully regular extensions still have exact return and are not sampled by these formulas.

## Exact JavaScript replay, 18,427,776 row words

```js

const mod4=x=>(x%4+4)%4;
let tested=0;
for(let d=0;d<64;d++){
 const [a,b,c,e,f,g]=Array.from({length:6},(_,i)=>d>>i&1?-1:1);
 const x=(-a-b+f+g)/2,y=(a+c-e+g)/2,z=(-b-c-e-f)/2;
 const M=[[0,x,y],[-x,0,z],[-y,-z,0]];
 const kind=[x,y,z].map(Math.abs).sort().join("");
 for(const n of [1,3,5,7]){
   let count=0;
   function rec(T,A,n0){
     if(n0===n){
       if(A.every((m,i)=>!m||mod4(M[i].reduce((s,c,j)=>s+c*T[j],0))===0))count++;
       tested++;return;
     }
     for(let i=0;i<3;i++)for(const s of [1,-1]){
       T[i]+=s;A[i]++;rec(T,A,n0+1);T[i]-=s;A[i]--;
     }
   }
   rec([0,0,0],[0,0,0],0);
   const cn={"001":3**n+28*2**n-11,"012":3**n+12*2**n+21,"111":3**n+45}[kind]*2**n/16;
   if(count!==cn)throw Error([d,n,kind,count,cn]);
 }
}
console.log(tested);

```
