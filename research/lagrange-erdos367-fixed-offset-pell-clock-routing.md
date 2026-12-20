# Fixed offsets give explicit Pell routing lanes

The [mixed-clock CRT rule](https://github.com/eliottcassidy2000/math/blob/111a4d6a53b3c79553a29b292d3451095d0c00d0/research/euler-erdos367-mixed-Pell-clock-exact-local-transfer.md) says the two whole-seed congruences are compatible exactly when their modulus gcd divides three. Here are two infinite families where the allowed shared three and the forbidden shared prime are both realized.

Fix a positive odd A and a nonzero odd integer c. Set s=A·2^j, m=2s+c, P=X_s, S=L_m in the linked notation, and take j large enough that m>0. Promote by the whole-seed multipliers P², S².

**Routing law.** Eventually gcd(P,m)=1 and

    gcd(2sP²,mS²) = gcd(A,mS²).

In particular, for A=3^u, c=3^v with u,v≥0, the gcd is exactly 3^min(u,v). The family A=c=3 genuinely shares a factor three and permits promotion. A=c=9 never does. For A=5,c=1 the mixed moduli are eventually coprime on even j and share five on odd j, although the two Pell seed values have disjoint prime supports on both subsequences.

## Proof

A prime q dividing P is odd and prime to three. Write a=2+sqrt(3). Its order in the unramified quadratic algebra mod q has 2-adic valuation j+2 since a^(2s)=−1. Conjugation inverts a, so q≡±1 mod 2^(j+2). If q also divides m, the positive cofactor h=m/q is bounded in terms of A,c. Reduction mod 2^j forces h=|c| once 2^j is large, since h≡±c there. Thus |c| divides A and q=(2A/|c|)·2^j+sign(c). The coefficient 2A/|c| is twice an odd integer, contradicting q≡±1 mod 2^(j+2). The signs cannot be interchanged once 2^j≥4. This proves the first assertion; the second follows because P and S have disjoint prime supports and m and S are odd.

The case A,c powers of three uses 3∤S and v₃(m)=v₃(c) when v₃(c)<v₃(A), with the reverse case giving the stated minimum directly. For A=5,c=1, 5∤m and the exact order of a mod 5 is 3: in the nonsplit quadratic algebra a²=−a−1 and a≠1. Thus 5|S precisely when 3|m, precisely for odd j. More generally a prime q≠3 dividing A can block routing either by dividing c or by having odd order dividing m. For fixed A,c the latter tests are eventually periodic in j, since the powers of 2 modulo each fixed odd order are periodic.

This extends [the originally coprime dyadic lanes](https://github.com/eliottcassidy2000/math/blob/9765052430bfac23dbdb5261ebc3cb3f587b4d6b/research/shannon-erdos367-balanced-dyadic-odd-full-residual-log-three-quarters.md). It is a compatibility classification, not a stronger lower-bound exponent or an Erdős upper bound.

```js
const checked=(()=>{
const gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a<0n?-a:a;};
let tests=0;
for(const [A,c] of [[1,1],[1,-3],[3,3],[3,-3],[9,3],[9,9],[5,1],[5,-1],[7,3],[15,7],[21,3],[11,-9]]){
 let x=1n,y=0n, values=[1n];const max=A*128+Math.abs(c);
 for(let i=1;i<=max;i++){[x,y]=[2n*x+3n*y,x+2n*y];values.push(x);}
 let sums=[1n];for(let i=1;i<=max;i++)sums.push(sums.at(-1)+2n*values[i]);
 for(let j=4;j<=7;j++){
  const s=A*(1<<j),m=2*s+c,P=values[s],S=sums[(m-1)/2],d=BigInt(A);
  if(gcd(P,S)!==1n)throw Error("support");
  if((1<<j)>4*(A+Math.abs(c))){
   if(gcd(P,BigInt(m))!==1n||gcd(2n*BigInt(s)*P*P,BigInt(m)*S*S)!==gcd(d,BigInt(m)*S*S))throw Error("routing");
   tests++;
  }
 }
}
return tests;
})();
if(checked!==27)throw Error("checksum");
```
