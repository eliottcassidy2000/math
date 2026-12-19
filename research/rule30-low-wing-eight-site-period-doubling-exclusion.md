# Rule 30 low-wing period doublings are separated by eight sites

For the public singleton orbit, set x_j(t)=u_t(−t+j), setting negative j to zero. The low-wing update is x_j'=x_(j−2) XOR (x_(j−1) OR x_j), with prime denoting the next time. Let P_j be the least eventual period of the prefix through j. Once the previous prefix has settled, bit j either encounters a reset (x_(j−1)=1), after which its period divides the old period, or integrates a periodic XOR drive and can double the period. A doubling at j requires x_(j−1)≡0 eventually; the new bit a=x_j is then complemented under translation by the old period P. The bit b=x_(j+1) follows b'=a OR b, hence is eventually 1.

**No further doubling is possible at j+1,…,j+7 if 2P≥4.** For the proof a doubling in that list would require that one of the seven coordinates x_j,…,x_(j+6) be identically zero eventually:

- a and b are not zero. Write c=x_(j+2), v=x_(j+3), d=x_(j+4), and z=x_(j+5). Thus c'=1 XOR a, so c is nonconstant and complemented by the old period P. If v were zero, its update would force c=1, impossible.
- If d were zero, it would force v=c. The two copies then update to 1 XOR c and 1 XOR a, forcing c=a, and a'=1 XOR a. This cannot double an even period.
- If z were zero, it would force d=v. Equating their updates gives 1 XOR (c OR v)=c XOR v. When c=0 the two sides disagree, forcing c=1 at all late times, impossible.
- If x_(j+6) were zero, it would force z=d. Equating their updates yields c=vd, where the multiplication is Boolean. Hence v'=1 XOR (c OR v)=1 XOR v, so v is alternating. But c=0 whenever v=0, contradicting c(t+P)=1 XOR c(t), because P is even.

Initially x_0=1, x_1 settles to 1, x_2 to 0, and x_3 toggles; no increase occurs at j+1,…,j+4 even for P=1, by the first two bullets up to exclusion of v. Thus the second increase cannot occur before 8. For W≥8 the entire prefix through W has eventual period dividing 2^e with e=2+floor((W−8)/8). The preperiod is at most W·2^e, since after earlier coordinates settle, a reset either occurs within one earlier period or the new XOR drive is already periodic up to a doubling.

## A widening strip in the exact edge-source split

Apply the [15-coordinate Cartier clock](https://github.com/eliottcassidy2000/abstract-structures/blob/a5344eda4c2f5f91d0df304e50499b3367e2593f/abstract-concepts/rule30-edge-source-dyadic-cartier-clock.md) to the sources on d=0,…,W−1, using x_d x_(d+1). For fixed site I, shift δ, and sampling base m≥1, the partial contribution at times m·2^k+δ and m·2^(k+2)+δ is exactly the same if
```
k ≥ e + ceil(log2(W+|I|+|δ|+3)) + 3.
```
Indeed a common power-of-two period 2^q exceeding the preperiod plus the shifts is available with q=e+ceil(log2(W+|I|+|δ|+3))+1, and the two-step section identity then holds from q+2. The same strip on both sides can now extend through width 8k−O(log k). This does not assert that the entire center has this dyadic period: both reads must use the identical strip, and the sources outside it are uncontrolled.

## Exact finite illustration

```js
const n=1000,M=(1n<<BigInt(n))-1n, U=x=>((x<<2n)^(x|(x<<1n)))&M;
let x=1n;for(let t=0;t<20000;t++)x=U(x);
const states=[x];for(let t=1;t<=32;t++){x=U(x);states.push(x);}
if(states[16]!==states[0])throw Error("not on measured cycle");
let p=1,jumps=[];
for(let i=0;i<n;i++){
 const mask=(1n<<BigInt(i+1))-1n, old=p;
 while((states[p]^states[0])&mask)p*=2;
 if(p!==old)jumps.push(i);
}
if(String(jumps)!=="3,8,29,400")throw Error(jumps);
```
The observed jump positions 3, 8, 29, 400 are finite evidence, not the universal upper bound's claimed extremizers.
