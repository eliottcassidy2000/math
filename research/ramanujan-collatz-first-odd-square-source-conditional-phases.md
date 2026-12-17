# The first later odd-square-source phases arrive at reverse length ten

On the [depth-64 no-111 residual dyadic classes](https://github.com/eliottcassidy2000/math/blob/3387c99cb9991a9d784bbf7b71029bbcddfc4547/research/fermat-collatz-no-111-sharp-64-8-dyadic-ternary-fresh-join-census.md), compare early fresh incoming tapes allowing an **odd square** smaller source. “Residual” means not already covered by an unmarked whole-dyadic receipt of reverse length at most eight; in particular the statement below is about *partial* receipts (more odd inverses than forward odds), not a classification of later whole-dyadic receipts. As in the published comparison bank, the slope and intercept tests refer to the least positive lifts in the depth-64 class.

There is no later-only partial phase at any budget up through nine. At ten, the later-only phases for an odd square source are exactly
```
n ≡ 53 (mod 81)   or   n ≡ 607 (mod 729).
```
These are 10 disjoint classes modulo 729. This is **not** the 11-class bonus for unrestricted sources: every one of the three receipts producing that bonus was 7 mod 8, as independently observed in the [length-15 square veto audit](https://github.com/eliottcassidy2000/math/blob/a00b43332b1f51175e0b961ef1632fd08b6ce493/research/fermat-collatz-length-15-square-veto-and-first-length-24-repair.md). The gain here occurs because the root bank is itself filtered to odd squares.

| Forward prefix | Source | Seed cylinder | Source after substitution |
|---|---|---|---|
| 1 | (512n−959)/729 | n=607+729u | 425+512u |
| 1101 | (64n−71)/81 | n=53+81u | 41+64u |

Both use the same inverse word `0011111101` (read backwards from the landing, with 0 denoting doubling). In both cases the incoming edge is fresh and the source slope is less than one. Example for the first prefix: 28,309 and 141²=19,881 first meet at 42,464, in one and ten shortcuts respectively. This small example illustrates the receipt, not the additional depth-64 promise.

## Why there are actual square lifts

Retain the original dyadic class n mod 2^64 before applying the ternary condition. On the intersection with n≡z mod 3^(h−k), where a receipt uses h odd inverses after k forward odds, the source is an arithmetic progression whose step is **a pure power of two**. In fact it is 2^(64+L'−t) for a tape of length L' at forward depth t. The 3^k contribution from the forward coefficient cancels all the ternary denominator after taking the prescribed ternary step. Thus an odd source residue 1 mod 8 is necessary and sufficient for arbitrarily large square values in this exact progression. Choose a square root modulo its power-of-two step (the standard square criterion for odd units), then increase that root by multiples of the step. These lifts retain the same forward class, same ternary class, and same receipt. The statement is existence of infinitely many square lifts, **not** that every lift is square.

The replay uses the exact affine numerator and computes the source mod 8 with odd divisors inverted. It compares the union at every early terminal prefix with the root mask already filtered to 1 mod 8. It suffices to stop at k≥L, because such a landing no longer gives a partial receipt. The [unrestricted length-ten comparison](https://github.com/eliottcassidy2000/math/blob/2161eb3628c1f35287fdb4dbe70795bc8f0cc5f1/research/collatz-no-111-first-new-later-ternary-phase-length-ten.md) supplies the forward class model and the uniform carry cutoff; here filtering does not change that height cutoff. This is the one-square counterpart to the [same-exponent first-drop veto](https://github.com/eliottcassidy2000/math/blob/399558047bad3731430cfa18bf4719b46a4b97f7/research/collatz-earliest-pell-square-rival-nonsquare-first-drop.md): imposing another square at the drop is a *second equation on the same lift*, not something licensed by the square root at the join. Compare the [archive's first-hit audit](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fold-right-edge-preimages-and-addressed-bit-audits.md).

```js
const mod=(x,m)=>(x%m+m)%m;
function inv(x,m){
 let y=m,u=1n,v=0n;
 while(y){const q=x/y;[x,y]=[y,x%y];[u,v]=[v,u-q*v];}
 if(x!==1n)throw Error("nonunit");return mod(u,m);
}
function run(L){
 const power=(a,j)=>a**BigInt(j), P=j=>power(3n,j), D=j=>power(2n,j);
 const size=Number(P(L)), root=new Uint8Array(size), ends=[];
 function mark(t,k,c,last,out){
  const d=D(t), a=P(k), n0=t?mod(-c*inv(a,d),d):0n;
  function rev(l,h,C,word){
   const M=D(l)*a, N=D(l)*c+d*C, den=d*P(h);
   if(h>k&&(M<den||M===den&&N<0n)&&N%P(k)===0n){
    const m=P(h-k), z=mod(-(N/P(k))*inv(M/P(k),m),m);
    if((M*n0+N)%d)throw Error("dyadic cancellation");
    const q=mod(((M*n0+N)/d)*inv(P(h),8n),8n);
    if(q===1n) for(let j=Number(z);j<size;j+=Number(m))out[j]=1;
   }
   if(l<L){rev(l+1,h,2n*C,word+"0");rev(l+1,h+1,2n*C-P(h),word+"1");}
  }
  if(last!==0)rev(1,0,0n,"0");if(last!==1)rev(1,1,-1n,"1");
 }
 mark(0,0,0n,-1,root);
 function forward(t,k,c,consecutive,out){
  if(k>=L){ends.push(out);return;}
  for(let b=0;b<2;b++){
   if(b&&consecutive===2||P(k+b)<=D(t+1))continue;
   const s=k+b, C=b?3n*c+D(t):c, dest=out.slice();
   if(s<L)mark(t+1,s,C,b,dest);
   forward(t+1,s,C,b?consecutive+1:0,dest);
  }
 }
 forward(0,0,0n,0,root);
 const extra=ends[0].map((x,i)=>x&&!root[i]?1:0);
 for(const m of ends) if(m.some((x,i)=>(x&&!root[i]?1:0)!==extra[i]))throw Error("unequal extra masks");
 for(let i=0;i<size;i++){
  const want=L===10&&(i%81===53||i%729===607)?1:0;
  if(extra[i]!==want)throw Error("unexpected phase "+i);
 }
}
for(let L=1;L<=10;L++)run(L);
```

## Neither shortest receipt permits a square chord at the same meeting

Keep the source equal to v² and require n+y=z² at its landing. For the prefix 1, elimination gives 1024z²=3645v²+5307, hence z²≡3 mod5, impossible. For prefix 1101 the corresponding equation is 1024z²=3483v²+4525. Set X=32z, Y=9v. The equation is X²−43Y²=4525. The positive norm-one unit ε=3482+531√43 reduces every positive solution to a representative with √4525≤X+Y√43<ε√4525: divide by ε until reaching that interval. Each representative still has nonnegative Y and satisfies Y<6965·68/13<37000. Exact enumeration gives only (2165,330) and (3640,555) in this entire search range. Modulo 288 each orbit has period 16. When X=0 mod32, the first orbit has Y=3 mod9 and the second has Y=6 mod9, so neither gives a shared state. This is a global reduction to two orbits, not an assertion that the bare Pell conic has no points.

This extension answers the same-address question for these *two named shortest tapes*. It does not exclude either square on another landing or another inverse word.

```js
const bases=[];let x=0n;
for(let y=0n;y<=37000n;y++){
 const N=4525n+43n*y*y;
 while(x*x<N)x++;
 if(x*x===N)bases.push([x,y]);
}
if(bases.map(a=>a.join(",")).join(";")!=="2165,330;3640,555")throw Error("Pell representatives");
for(const [X,Y] of bases){
 let x=X%288n,y=Y%288n,k=0;
 do{
  if(x%32n===0n&&y%9n===0n)throw Error("shared square phase");
  [x,y]=[(3482n*x+22833n*y)%288n,(531n*x+3482n*y)%288n];k++;
 }while(x!==X%288n||y!==Y%288n);
 if(k!==16)throw Error("period");
}
```
