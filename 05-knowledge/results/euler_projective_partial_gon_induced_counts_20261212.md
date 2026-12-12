# Partial Frobenius twists lose physical guards, with a cyclic no-adjacency rule

[Full rotation twists are induced](hadamard_cyclic_frobenius_induced_polarity_prime_gons_20261212.md), whereas [composite projective direction polygons](euler_projective_composite_gon_frobenius_stabilizers_20261212.md) also have proper-order rotations. Partial twists can lose many classes at the determinant normalization. The first exact nonzero losses occur at lengths 15 and 21:

| Length N | Proper twist order k | Projective classes per twist | Induced classes by unsigned step | Induced order-three stabilizers per twist |
| --- | --- | --- | --- | --- |
| 15 | 5 | 2500 | 1390, 1345 | 10 |
| 21 | 7 | 279888 | 229320, 229698, 229551 | 42 |
| 25 | 5 | 375000 | 58925, 59675 | 0 |

Here the field is F_(2^N) with its Frobenius generator, and a twist of order k descends to F_(2^k). Twists of order three at lengths 15 and 21 are empty, since there are only six exact-degree-three points. All full-order twists are induced. The resulting **Frobenius-fixed physical dihedral classes** are 1637 at N=15, 132647 at N=21, and 2241704 at N=25. The first two have four and eighteen nonfree classes respectively; all nonfree classes survive. For these lengths, adding the geometric order-three rotation to a proper twist generates the full rotation group, so that survival also follows structurally.

## Where the no-adjacency rule comes from

Let a proper twist have order k and set h=N/k. For a potential chord of a fixed offset d not equal to 0 or +/-1, let f_d(i)=1 when the determinant-normalized chord i to i+d is present. Frobenius transport forces f_d to be constant modulo h. The determinant-one graph is C4-free: if f_d(i) and f_d(i+1) were both one, then i,i+1,i+1+d,i+d would form a four-cycle with the two consecutive sides. Hence each offset can occupy only an independent set of the residue cycle C_h. This is a *cyclic* no-adjacent-selections rule: a chord on the first residue is incompatible with one on the last. For h=1 it proves the full twist result. For h=3 a given offset can occur on at most one lane. This is necessary, not a claim that all such collections of chord flags are realizable.

## Exact replay

Select the first point of each of h disjoint length-k orbits. Use the full six-element PGL2(F2) orbit to choose the minimum first point; the action on a degree-k>=3 point is free. Every first point of the other Frobenius cycles is then still available literally. Write affine representatives as (1,x_i). In multiplicative logs, normalize consecutive determinants by u_i+u_(i+1)=-log(x_i+x_(i+1)). Odd length gives a unique solution. Inspect the remaining determinants modulo 2^k-1 using integer addition. A stabilizing one-third rotation must act as one of the rational order-three maps 1/(x+1) and 1+1/x, so the last count is literal as well.

For a rotation step h*u with u a unit mod k, write the lanes using the power Frob^(u^(-1)) of the field generator. Reversal exchanges a power and its negative without changing the count, so only half the units are replayed. The listed steps index these inverse powers. Unlike the unguarded projective count, the induced count depends on the step, not only its order. The displayed dihedral totals use twisted Burnside, adding each proper-order count twice and the full-order count once per unit step, then dividing by 2N.

```js

function count(N,k,power=1){
 const q=1<<k,M=q-1, deg=x=>31-Math.clz32(x);
 function rem(a,b){while(a&&deg(a)>=deg(b))a^=b<<(deg(a)-deg(b));return a;}
 let f=0;for(let p=q+1;p<2*q;p+=2){let ok=true;for(let g=2;g<1<<((k>>1)+1);g++)if(rem(p,g)===0){ok=false;break;}if(ok){f=p;break;}}
 function mul(a,b){let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&q)a^=f;}return z;}
 const lg=new Int16Array(q),orbit=new Int16Array(q), inv=new Int16Array(q);
 let x=1;for(let i=0;i<M;i++){lg[x]=i;x=mul(x,2);if(x===1&&i<M-1)throw Error("2 not generator");}
 for(let a=1;a<q;a++)for(let b=1;b<q;b++)if(mul(a,b)===1){inv[a]=b;break;}
 const ok=[];
 for(let a=2;a<q;a++){let x=a,small=a,n=0;do{x=mul(x,x);small=Math.min(small,x);n++;}while(x!==a);if(n===k){ok.push(a);orbit[a]=small;}}
 const canon=ok.filter(a=>a===Math.min(a,a^1,inv[a],inv[a]^1,inv[a^1],inv[a^1]^1));
 const h=N/k,L=new Int16Array(N),delta=new Int16Array(N),u=new Int16Array(N);
 const used=new Uint8Array(q),out={N,k,raw:0,induced:0,nonfree:0};
 function eval0(){
  out.raw++;
  let y=0;
  for(let i=0;i<N;i++){const v=lg[L[i]^L[(i+1)%N]];delta[i]=v;y=v-y;}
  u[0]=((M-y)*(M+1)/2)%M; // y is alt sum, u0=-y/2
  if(u[0]<0)u[0]+=M;
  for(let i=1;i<N;i++){let b= -delta[i-1]-u[i-1];while(b<0)b+=M;u[i]=b;}
  if((u[N-1]+u[0]+delta[N-1])%M)throw Error("bad norm");
  for(let i=0;i<N;i++)for(let j=i+2;j<N;j++)if(!(i===0&&j===N-1)){
   if((u[i]+u[j]+lg[L[i]^L[j]])%M===0)return;
  }
  out.induced++;
  if(N%3===0){
   const s=N/3;
   if(L.every((v,i)=>L[(i+s)%N]===inv[v^1])||L.every((v,i)=>L[(i+s)%N]===(inv[v]^1)))out.nonfree++;
  }
 }
 function rec(j){
  if(j===h){eval0();return;}
  for(const a of (j===0?canon:ok)){
   const b=orbit[a];if(used[b])continue;used[b]=1;
   let x=a;for(let i=j;i<N;i+=h){L[i]=x;for(let w=0;w<power;w++)x=mul(x,x);}
   rec(j+1);used[b]=0;
  }
 }
 rec(0);return out;
}

for (const [N,k] of [[15,5],[21,7],[25,5]]) console.log(Array.from({length:(k-1)/2},(_,j)=>count(N,k,j+1)));
```
