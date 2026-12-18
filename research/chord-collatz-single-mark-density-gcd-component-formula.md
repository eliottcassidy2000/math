# The single-mark gap density is 54.9497083 percent

[Euler's exact representation criterion](./chord-collatz-single-mark-exact-gap-density.md) associates each exponent h≥3 with two classes among even gaps, exact up to finitely many early exceptions for that h. The union's actual density is much smaller than the union bound 46/65: it lies strictly between **0.5494970827334 and 0.5494970831991**. The exact inclusion-exclusion depends on the connected components of a gcd graph, not a product of independent success rates.

Write g=2n and M_h=2^h−3. The conditions are 6n≡±1 mod M_h. For a finite set S of exponents, make a graph with an edge h—k when gcd(M_h,M_k)>1. An assignment of signs can be glued by CRT exactly if it is constant on each connected component: an opposite pair would force the odd common divisor (>1) to divide 2, and compatible pairwise residues are sufficient for noncoprime CRT. Each compatible sign assignment gives one distinct class modulo lcm_(h∈S) M_h. Thus with c(S) components the intersection density is

    2^c(S) / lcm_(h∈S) M_h.

Signs are not separately independent, but component signs are. The empty intersection is not needed in the nonempty inclusion-exclusion for the union.

If a later modulus is divisible by an earlier modulus still in the list, its two classes lie inside the earlier union and it can be discarded. For h≤32 this leaves 21 entries

    3,4,5,6,8,9,10,12,13,14,17,18,20,21,22,24,25,26,29,30,32.

Exact integer inclusion-exclusion gives the truncated union density with decimal floor to 18 places 0.549497082733401190. The omitted tail is at most 2^(1−32)/(1−3/2^33). The exclusions for y=1 do not alter finite-stage density; the uniform tail estimate from Euler's note makes the limiting statement independent of all those small exceptions. This measures admissible gap lengths relative to all even gap lengths, not Hamilton counts relative to the odd integers.

The [common residue-bank arithmetic](./gilbreath-depth118-singleton-bank-first-joint-veto.md) is an independent example of why individually permitted placements may not compose. The [same parity modular loss code](./gilbreath-depth118-modulus-sum-exact-fault-budgets.md) uses a different lcm gate on the physical integer read. The [exact prime-averaged path selector](./chord-prime-hamilton-fourier-even-forests.md) averages over an affine character space instead of these signed CRT components. No implication for any missing Chan–Pak number is claimed.

```js
function calc(H){
 const gcd=(a,b)=>{while(b){[a,b]=[b,a%b];}return a};
 let a=[];for(let h=3;h<=H;h++){let m=(1n<<BigInt(h))-3n;if(a.every(([k,q])=>m%q))a.push([h,m]);}
 let L=1n;for(const [h,m] of a)L=L*m/gcd(L,m);
 let mask=a.map(([h,m],i)=>a.reduce((z,[k,q],j)=>gcd(m,q)>1n?z|(1<<j):z,0));
 let sum=0n;
 function visit(i, l, n, comps){
   for(;i<a.length;i++){
     let M=1<<i,C=[];for(const c of comps){if(c&mask[i])M|=c;else C.push(c);}C.push(M);
     let q=a[i][1],l1=l*q/gcd(l,q);
     sum+=(n&1?-1n:1n)*(1n<<BigInt(C.length))*(L/l1);
     visit(i+1,l1,n+1,C);
   }
 }
 visit(0,1n,0,[]);
 let g=gcd(sum,L);return {H,set:a.map(z=>z[0]),num:String(sum/g),den:String(L/g),scaled:String((10n**18n*sum)/L)}
}
const t=calc(32);
if(t.set.length!==21||t.scaled!=="549497082733401190")throw Error(JSON.stringify(t));
```
