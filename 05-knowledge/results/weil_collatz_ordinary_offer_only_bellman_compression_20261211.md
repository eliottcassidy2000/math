# Exact offer-only compression of the ordinary ternary Collatz readout game

In the finite ordinary (+1) inverse game with d retained ternary digits and one further reveal, put M=3^d and K=2M/3. This is the game of the [exact 13- and 15-visible-digit rates](https://github.com/eliottcassidy2000/math/commit/5e4faa082f2147f5facba1c4f56947a3fa301756) and [finite rational drift theorem](https://github.com/eliottcassidy2000/math/commit/2c66817fad45c05b2d7c40359ec9837d472bf218), not Collatz descent. For d>=2, every positive-horizon value array is determined by only K/3 retained entries. A Bellman step can scan the K accepted offers in the revealed cycle rather than its 3K positions, with no bounded-gap guess. A separate consequence bounds the number of normalized arrays during cycle search by binom(K+K/3−1,K/3−1).

## Collapse the deterministic waiting stretches

Let C_A(u) be the controller's optimal positive-gap cost after a revealed unit u mod 3M, with retained terminal payoff A. At v there is a legal zero-gap offer exactly when v=4 or 7 mod 9, with payoff A(((v−1)/3) mod M). Write W_A(v) for that payoff or infinity if no offer. Then
```
 C_A(u) = 1+min(W_A(2u), C_A(2u)).
```
The factor of 1 charges the first doubling. For each retained y, its three lifts project under doubling bijectively onto the lifts of 2y. Because the tests mod 9 agree for all three lifts, the least **positive** distance g(y) to the next offer is also the same for all of them. Put v_y=2^(g(y))*y mod M. If L_A(v)=min(W_A(v),C_A(v)) at an offer, define B(v_0) as the maximum of L_A over the three lifts of the retained offer v_0. It follows exactly that
```
                  F(A)(y)=g(y)+B(v_y).
```
B is uniquely read back as F(A)(v_0/2)-1. This factorization is for every old terminal payoff A, not only one normalized orbit. After the zero boundary step, one may feed back B without reconstructing the whole A array.

Along the revealed doubling cycle visit only its offer positions v_i. If h_i is the positive gap to the next offer, then
```
                L_i=min(W_i,h_i+L_(i+1)).
```
At a minimum offer W_i, the value L_i equals W_i, since every nontrivial continuation adds positive cost. Starting there and sweeping backward after it, once around the offer cycle, computes all L_i exactly without a warm-up. There are K offers at the higher precision, and projection to the lower offer cycle is three laps of K/3 offers. Take the maximum L_i across the corresponding slots. Values outside the offers need not be stored. To obtain the maximum of the original F(A), add to each B(v) the gap from the *preceding* retained offer and maximize: this is the longest positive wait in that block.

## A smaller finite normalized state space

For a value array V in the image of F define D(y)=1+V(2y)−V(y). Each D(y) is a nonnegative integer: the controller can always take one positive doubling and continue instead of stopping, and the three revealed lifts are permuted bijectively. If 2y is not an offer, the inequality is equality by the recurrence, so D(y)=0. Around the retained cyclic orbit the D(y) sum to K. Thus a normalized state injects into the weak compositions of K into the K/3 predecessor slots of offers. The displayed binomial replaces the naïve exponential bound with variable alphabet size; it is an upper bound, not an assertion all these states occur. It also makes the one-sided span bound transparent, since V(y)≤1+V(2y) around one cycle. Terminal zero itself need not have the image shape, but every horizon >=1 does.

### Exact replay (Node.js)

The small-depth controls compute the literal maximum over three lifts and minimum over all 2M positive gaps. The larger test compares the entire compressed arrays for the [short raw certificate at 13 visible digits](https://app.slack.com/archives/C0CR5PHT4LR/p1796950445880539). Since the reconstruction is a fixed coordinate read plus g(y), a translated compressed equality is a translated full-array equality on every state.

```js
const G=[0,2,1,0,2,3,0,4,1], accept=x=>x%9===4||x%9===7;
function game(d){
 const M=3**d,K=2*M/3,m=K/3,full=3*M;
 const at=new Int32Array(M),zslot=new Int32Array(K),zgap=new Uint8Array(K),gap=new Uint8Array(K);
 let o=4;
 for(let j=0;j<m;j++){at[o]=j;o=o*(2**G[o%9])%M;}
 if(o!==4)throw Error();
 o=4;
 for(let k=0;k<K;k++){
  const z=((o-1)/3)%M,t=G[z%9];
  zslot[k]=at[z*(2**t)%M];zgap[k]=t;gap[k]=G[o%9];o=o*(2**gap[k])%full;
 }
 if(o!==4)throw Error();
 const next=new Int32Array(m),A=new Int32Array(K);
 return {M,m,K,at,gap,value:(B,y)=>G[y%9]+B[at[y*(2**G[y%9])%M]],
  step(B){let k0=0;for(let k=0;k<K;k++){A[k]=B?B[zslot[k]]+zgap[k]:0;if(A[k]<A[k0])k0=k;}
   next.fill(-1);let c=A[k0],j=k0%m;next[j]=c;
   for(let l=1,k=k0;l<K;l++){if(--k<0)k=K-1;if(--j<0)j=m-1;c=Math.min(A[k],gap[k]+c);if(c>next[j])next[j]=c;}
   return new Int32Array(next);
  },
  max(B){let v=0;for(let j=0;j<m;j++)v=Math.max(v,B[j]+gap[(j+m-1)%m]);return v;}
 };
}
const ck=x=>{if(!x)throw Error('certificate failed')};
for(let d=2;d<=5;d++){
 const T=game(d),M=T.M;let A=new Int32Array(M),B=null;
 for(let h=1;h<=7;h++){
   B=T.step(B);const N=new Int32Array(M);let hi=0;
   for(let y=1;y<M;y++)if(y%3){
     let w=0;
     for(let l=0;l<3;l++){
       let v=y+l*M,best=1e9;
       for(let e=1;e<=2*M;e++){
         v=2*v%(3*M);
         if(accept(v))best=Math.min(best,e+A[((v-1)/3)%M]);
       }
       w=Math.max(w,best);
     }
     N[y]=w;hi=Math.max(hi,w);ck(w===T.value(B,y));
   }
   ck(hi===T.max(B));A=N;
 }
}
for(const [d,h0,h1,c,b,intercept] of [[12,68,172,223,104,430]]){
 const T=game(d);let B=null,S,hi=0;
 for(let h=1;h<=h1;h++){B=T.step(B);hi=Math.max(hi,b*T.max(B)-c*h);if(h===h0)S=B;}
 ck(hi===intercept&&B.every((v,i)=>v===S[i]+c));
}
```

Archive cues: [the five persistent king-strip modes](https://github.com/eliottcassidy2000/math/commit/112883af70a0eb4743c8c0731fdf13a5266d566e) distinguish modes worth retaining from waiting moves; [the Mahler triangular quotient](https://github.com/eliottcassidy2000/math/commit/723fce23487936ac149280b31f5518cdbfa56273) suggests proving a literal reconstruction map, not assuming a quotient round-trips; [the arborescence relaxation](https://github.com/eliottcassidy2000/math/commit/b03097a122e5a1be9465ca8d663eb0e054960ff6) suggests separating the exact reduction from a mere counting bound.
