# Adjacent strong Hamilton counts with an exact superlinear Collatz excursion

Take the [strong adjacent-count tournament construction](https://github.com/eliottcassidy2000/math/commit/9903ebc071b04c87069f23bc2ed4547f6f5d3ce4):
```
N_-(w)=77*2^w-33,       N_+(w)=77*2^w-31 .
```
Both occur as Hamilton-path counts for every positive integer width w, with a fixed reversal of one internal triangle relating the two tournaments. Use the shortcut Collatz map T(x)=x/2 for even x, (3x+1)/2 for odd x. For all w>=128:

* First descent below the starting count is at step 12 for the lower count and step 2 for the upper count.
* Their *last* visits below their respective starting counts in steps 0 through w occur at steps 111 and 92, respectively.
* At step w, both have grown to Theta(N(w)^alpha), with alpha=7 log_2(3)/11=1.00861250045...>1. There is an exact 11-phase exit law: along each residue of w modulo 11, the height minus a fixed negative offset grows by a factor 2187 when w increases by 11.

This is a finite-cycle shadow: it states nothing about the positive orbit after step w or about ordinary Collatz convergence.

## Proof: a positive orbit shadows an expanding negative cycle

Put c=-33 or -31, c_t=T^t(c), and let a_t be the number of odd steps before time t in this negative orbit. An exact induction from the congruence N_c(w)=c mod 2^w gives
```
T^t(N_c(w)) = 77 * 3^a_t * 2^(w-t) + c_t,     0<=t<=w.
```
For t<w the added term is even, so the parities agree and the same branch is taken. At t=w the added term is odd, so the parities differ and the common branch history is *exactly* w steps long.

The seed -33 enters the orbit below at -61 after seven steps, and -31 enters at -34 after three:
```
-61,-91,-136,-68,-34,-17,-25,-37,-55,-82,-41 -> -61 .
```
There are seven odd steps in eleven. From the entrance on, a_(t+11)=a_t+7 and c_(t+11)=c_t. Taking t=w gives the exact exit formula and growth exponent, since 2187>2048. The exponent and the 11 phase constants arise from an expanding negative affine return relative to the standard 2-adic scale, not from a claim that the positive orbit lies in a cycle.

For the precise return pattern put L_t=3^a_t-2^t. The comparison with the starting count is the sign of 77*2^(w-t)*L_t+c_t-c. For t<=128, direct integer checks at w=128 show that for t>0 its sign equals the sign of L_t; increasing w preserves this. For t>=128 the first eleven L_t are all at least 4, and after that the identity L_(t+11)=2048*L_t+139*3^a_t makes the lower bound persist in every residue. Thus for 128<=t<=w the positive leading term is at least 308 while |c_t-c|<=211. The exact visit lists below the starting height are:
```
-33: 12,13,23,24,34,35,45,46,56,67,78,89,100,111
-31: 2,4,5,15,16,26,27,37,48,59,70,81,92
```

## Replay

Includes the finite inequalities that start the proof and literal positive-orbit replays up to width 1024. Every comparison is integral.

```js

const step=x=>x&1n?(3n*x+1n)/2n:x/2n;
const cases=[[-33n,7,[12,13,23,24,34,35,45,46,56,67,78,89,100,111]],
             [-31n,3,[2,4,5,15,16,26,27,37,48,59,70,81,92]]];
for(const [c,start,list] of cases){
 const W=128,p=[],C=[];
 let a=1n,y=c;
 for(let t=0;t<=150;t++){
  C.push(y);p.push(a);
  if(y&1n)a*=3n;
  y=step(y);
 }
 for(let t=start;t<=139;t++)if(C[t+11]!==C[t]||p[t+11]!==2187n*p[t])throw Error('cycle');
 let x=77n*2n**BigInt(W)+c,H=x,T=[];
 for(let t=0;t<=W;t++){
  const pt=p[t],den=2n**BigInt(t),Y=77n*pt*(2n**BigInt(W-t))+C[t];
  if(Y!==x)throw Error('shadow');
  if(t&&((x<H)!==(pt<den)))throw Error('threshold');
  if(x<H)T.push(t);
  x=step(x);
 }
 if(T.toString()!==list.toString())throw Error('list');
 for(let t=128;t<139;t++)if(p[t]-2n**BigInt(t)<4n)throw Error('gap');
 for(const w of [128,129,130,200,512,1024]){
  let z=77n*2n**BigInt(w)+c,y=c,A=1n,U=[];
  const X=z;
  for(let t=0;t<=w;t++){
   if(z!==77n*A*(2n**BigInt(w-t))+y)throw Error('long replay');
   if(z<X)U.push(t);
   if(t<w&&(z&1n)!==(y&1n))throw Error('first mismatch');
   if(t===w&&(z&1n)===(y&1n))throw Error('exit mismatch');
   if(y&1n)A*=3n;
   z=step(z);y=step(y);
  }
  if(U.toString()!==list.toString())throw Error('long thresholds');
 }
}
console.log('both seeds and all exact assertions passed');

```
