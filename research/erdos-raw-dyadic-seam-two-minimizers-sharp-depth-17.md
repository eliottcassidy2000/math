# The raw seam minimum stabilizes at exactly repeat/switch length 17

In the four-label omission reference model, the two eventual minimizers of the strictly positive unnormalized raw seam defect are already the **only** minimizers at every repeat/switch length L≥17 (minimal dyadic depth m≥19). This is sharp as a persistent threshold: both lose at L=16. The words are
```
start (1,0):   B^(L−2)AB    and    B^(L−5)ABBAB .
```
The earlier proofs of [Shannon](https://github.com/eliottcassidy2000/math/blob/21a39e9b7f918a6964f3e1184a885d0e6748c0db/research/shannon-erdos-dyadic-raw-gap-eventual-exact-two-words.md) and [Weil](https://github.com/eliottcassidy2000/math/blob/c9d966aa7c8bd2050c8d62834138a90e6d72fb9c/research/weil-erdos-raw-dyadic-seam-exact-two-minimizers.md) gave the eventual pair, without a certified onset. The key here is a moving integer lower bound, rather than a limiting Perron bound.

## The moving three-coordinate invariant

Use A:(u,v,w)↦(4u,6v,v), B:(u,v,w)↦(v,4(u+w),4u), and g=(2,−3,2)^T. The nonzero starting rows are (4,0,0), (0,4,4), (0,4,0), in marks (0,0),(0,1),(1,0). Define x_n=(0,4,0)B^n=(U_n,V_n,W_n), S_n=U_n+W_n. Call a row regular if u,v>0. We claim that from length 15 onwards every regular row has
```
u≥U_n,   v≥V_n,   u+w≥S_n.
```
At length 15 the integer baseline is (9240576,27000832,12058624). Direct exact replay below gives the bounds and the only equality patterns. For their propagation, take λ the Perron root of B, 3<λ<31/10, and ℓ=(1/λ,1,4/λ²). The baseline row x_15 lies componentwise between 27,000,000 ℓ and 29,000,000 ℓ, directly by these bounds on λ. Positivity of B propagates both envelopes multiplied by λ^(n−15). In particular 4U_n>V_n and 6V_n>4S_n since 108/λ>29 and 162>29λ. The equalities at a regular row therefore update with exactly the same bits as in the Perron invariant: if (I,J,K) test the three equalities, the B update is (J,K,I∧J), and the A update is (0,0,I∧J). Both preserve the lower bounds.

For clarity, the exceptional rays cannot enter with an equality at a later checkpoint. At length n≥15 the pure-u ray has u≥4^n, and any row with u=0,v>0 has v≥4^n and w≥v/6. To see this, the pure-u words are (0,0):A^n or (1,0):B A^(n−1). A zero-u row comes from a streak of A after a pure-u switch, or from an all-A word from a v-start. Its v is at least 4^n by the explicit factors 4 and 6. The first newly regular row can only be a B child of a zero-u row, giving u≥4^n, v≥(2/3)4^n and u+w≥4^n. These strictly dominate the next baseline since its three reads are at most 4λ^(n+1), by the preserved right Perron read (λ,1,4/λ)^T and (2/3)(40/31)^15>4(31/10). The pure-u ray does not become regular in one step.

At checkpoint 15 the only nonempty flag patterns are, at mark (1,0),
```
B^15: all three;   B^14 A: K only;
B^13 AB: J only;   B^12 ABB: I only.
```
The flag updates and strict exceptional entry imply the analogous four words at every n≥15. In particular exactly B^n and B^(n−3)ABB attain the first-coordinate baseline U_n among regular rows.

## No other ending competes

For L≥21 inspect the terminal word. If it ends in AB then its absolute nonzero read is 16u just before AB, so the first-coordinate invariant gives exactly the two minimizers above among regular inputs. Every other ending has one of the terminal forms A, AB^j (2≤j≤5), B^6 (the last six letters suffice). For each such terminal ending of length d, the input length n=L−d is at least 15. On a regular input the moving invariant implies the Perron lower bounds of [Cauchy's suffix calculation](https://github.com/eliottcassidy2000/math/blob/453dac85276f3e199bfd4109b02f9dafe6df3c31/research/cauchy-erdos-dyadic-raw-gap-exact-perron-constant.md), scaled by 27,000,000 λ^(n−15). All its normalized ending bounds exceed 1. The resulting read exceeds 27,000,000 λ^(L−15), whereas the candidate 16U_(L−2) is at most (16·29,000,000/λ³)λ^(L−15), strictly smaller.

For an exceptional input, A, AB, ABB, ABBB, ABBBB, ABBBBB, BBBBBB give minimum positive absolute coefficients respectively 8,16,16,64,64,1280,576 times its nonzero coordinate u or v. These are direct products with g on the rays above (for B^6 the coefficients have a single sign). For each terminal length d in this list, the stated coefficient times 4^15 exceeds 16·29,000,000 λ^(d−3) using 3<λ<31/10; the ratio only improves with n. Thus no exceptional input beats the pair either.

## Exact finite bridge

This replay checks the length-15 flag certificate on every regular row, confirms that the prescribed pair is not a minimizer at L=16, and confirms that the pair is the full minimizing set at 17≤L≤20. All arithmetic on rows is BigInt.
```js
const A=([u,v,w])=>[4n*u,6n*v,v], B=([u,v,w])=>[v,4n*(u+w),4n*u];
const starts=[[4n,0n,0n],[0n,4n,4n],[0n,4n,0n]];
function run(L){
 let min=null,winners=[], flags=[];
 function go(x,mark,len,word){
   if(len<L){go(A(x),mark,len+1,word+"A");go(B(x),mark,len+1,word+"B");return;}
   const [u,v,w]=x;
   if(L===15&&u&&v){
     const U=9240576n,V=27000832n,S=9240576n+12058624n;
     if(u<U||v<V||u+w<S)throw Error("lower bound");
     const k=(u===U?4:0)+(v===V?2:0)+(u+w===S?1:0);
     if(k)flags.push(mark+":"+word+":"+k);
   }
   let z=2n*u-3n*v+2n*w;if(z<0n)z=-z;
   if(z>0n&&(min===null||z<=min)){if(min===null||z<min){min=z;winners=[];}winners.push(mark+":"+word);}
 }
 for(let i=0;i<3;i++)go(starts[i],i,0,"");
 if(L===15){
   const exp=[["B".repeat(15),7],["B".repeat(14)+"A",1],
    ["B".repeat(13)+"AB",2],["B".repeat(12)+"ABB",4]].map(([w,k])=>"2:"+w+":"+k);
   if(flags.sort().join()!==exp.sort().join())throw Error("flag certificate");
 }else{
   const exp=["2:"+"B".repeat(L-2)+"AB","2:"+"B".repeat(L-5)+"ABBAB"];
   if(L===16 ? winners.some(w=>exp.includes(w)) : winners.sort().join()!==exp.sort().join())
    throw Error("optimizer at "+L);
 }
 return [L,String(min)];
}
console.log([15,16,17,18,19,20].map(run));
```
Here the exact onset is for the shared reference model only. It does not settle either unrestricted Erdős problem.
