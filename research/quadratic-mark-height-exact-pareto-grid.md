# A Gaussian grid gives the whole moving-mark height tradeoff

In the [positive quadratic Frobenius comparison](https://github.com/eliottcassidy2000/math/commit/f7700a67bd2836440eb9bc5e1b9f76199f5ff105), keep the rational-numerator first mark \(x=a/\sqrt D\), \(a\in\mathbb Z\), and require it to generate at the ramified primes: \(\gcd(a,D)=1\). [The first mark-size threshold at 5](https://app.slack.com/archives/C0CR5PHT4LR/p1797042717424739) and [its generalization to a single prime](https://github.com/eliottcassidy2000/math/commit/1cc865807e178c7ce12b2cfd826eef1df521dc1a) identify the first cutoff. The exact change of integer coordinates below gives **all** cutoffs and distinguishes ramified from all-prime generation at small norms.

## The integral change of coordinates

Let c be even, \(D=c^2+1\) squarefree, and \(s=c+kD/M\) the new slope obtained by flipping the ramified signs at an odd divisor \(M>1\) of D. Thus \(k\) is a unit modulo M and \(2c+kD/M=0\bmod M\). For any first mark a, subtract an arbitrary half-integer \(\ell/2\) from \(as/D\) in the second sheet. The smallest norm with that choice of \(\ell\) is
\[
 H(a,\ell)=2a^2/D+(\ell\bmod2)/2+2D(as/D-\ell/2)^2 .
\]
Indeed the second sheet's rational real part can be zero when \(\ell\) is even and \(\pm1/2\) when it is odd.

Define \(j=M\ell-2ka\) and \(b=2Ma-jc\). Then \(2Mac-jD=bc-j\), while the parity of \(\ell\) is the parity of j. The height becomes exactly
\[
 H(a,\ell)=\frac{j^2+b^2}{2M^2}+\frac{j\bmod2}{2},
 \qquad a=\frac{jc+b}{2M},
 \qquad b\equiv rj\pmod{2M^2},
\]
where r is the even residue congruent to \(-c-Mk^{-1}\pmod{M^2}\). For the norm equality use \((jc+b)^2+(bc-j)^2=D(j^2+b^2)\). For the congruence, \(\ell=(j+2ka)/M\) is integral exactly when \(k b+j(kc+M)=0\bmod M^2\), while \(2Ma=jc+b\) must be even; these conditions also suffice. The flipped slope equation implies \(r^2=-1\bmod M^2\). Ramified generation requires j coprime to M, and for every \(p\mid D/M\), it requires \(jc+b\not\equiv0\bmod p\). Thus the exact search for a bounded norm and constrained mark is a disk-and-strip search in a fixed congruence grid, followed by the residual prime filters. There is no asymptotic approximation in the coordinate formula.

## At five, the first best heights are exactly 7, 4, 1

Take \(c=650t+2\) with \(t\ge1\), \(D=c^2+1\) squarefree, \(M=5,k=1\). Then \(b\equiv18j\bmod50\). To get squared norm at most seven, both coordinates have absolute value at most eighteen. Up to simultaneous sign, the only grid points with \(5\nmid j\) are
\[
(j,b;H)=(1,18;7),\ (2,-14;4),\ (3,4;1),\ (6,8;2),\ (8,-6;2),\
(9,12;5),\ (11,-2;3),\ (14,2;4),\ (17,6;7).
\]
Any extra nonminimal real part can only increase the listed norm for a given mark. Since \(c\ge652\) the listed marks are ordered by positive j. The first three rows all pass the ramified unit test: the only possible extraneous primes come from \(j^2+b^2=325,200,25\), respectively, and \(c\equiv2\bmod650\) excludes the bad divisibilities. The exact smallest first-mark budgets \(|a|\) for norms at most \(7,4,1\) respectively are therefore
\[
 \frac{c+18}{10},\qquad \frac{2c-14}{10},\qquad \frac{3c+4}{10}.
\]
From the first cutoff to just before the second the minimum is 7; from the second to just before the third it is 4; thereafter it is 1. In normalized units the cutoffs approach \(1/10,1/5,3/10\). This extends the first-step bound to an exact discrete initial tradeoff.

## All primes: none of those norm-one or norm-two marks works

Here the allowed first numerator is still an integer a, not an arbitrary element of the quadratic integer ring. For the [all-prime test](https://github.com/eliottcassidy2000/math/commit/38279f6e261a16b94884488b7398aa538368c53e), a split prime reads the first sheet, so any split prime dividing a disqualifies the vector. An inert prime reads the second sheet, which is automatically a unit whenever its trace is \(\pm1\). At ramified primes the preceding coprimality condition still applies.

The only norm-one and norm-two rows have \((j,b)=(3,4),(6,8),(8,-6)\), up to sign. The first two have first numerators \(1+195t\) and \(2(1+195t)\); the last has \(1+520t\). If an odd prime divides one of these positive numerators, it is prime to \(5j\) (apart from the explicit harmless factors in j that cannot divide the numerator), and
\[
 D\equiv (j^2+b^2)/j^2\pmod p .
\]
The numerators \(25,100,100\) on the right are nonzero squares at such primes, so they split. The third numerator is odd. If \(1+195t\) is even, t is odd and c is divisible by four, so 2 splits as well. Since \(1+195t\) and \(1+520t\) both exceed one, each of the three marks is disqualified. The same conclusion holds for nonminimal second-sheet real parts: changing it costs at least 2 in the even-parity sector and at least 4 in the odd one, and the minimizing norm is already positive.

For norm three, only \((j,b)=(11,-2)\) is legal up to sign; the other norm-three grid option has \(5\mid j\). Its numerator is \(a=2+715t\), and the second trace is \(\pm1\). For an odd prime dividing a the displayed identity has numerator \(125\), so the prime is inert exactly when it is \(2\) or \(3\bmod5\), by quadratic reciprocity. The primes 5 and 11 do not divide a. If 2 divides a, t is even and \(D=5\bmod8\), so 2 is inert. Therefore an all-prime norm-three mark exists **exactly when every odd prime factor of \(2+715t\) is \(2\) or \(3\bmod5\)**. At \(t=4\), \(c=2602,D=6{,}770{,}405=5\cdot1{,}354{,}081\) and \(a=2862=2\cdot3^3\cdot53\); the minimum over all-prime-generating rational-numerator marks is exactly three. No infinitude claim is made for this prime-factor condition. No conclusion is made about arbitrary first numerators in \(A\), or about an absolute shtuka.

## Exact arithmetic replay

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const primes=n=>{const out=[];for(let p=2;p*p<=n;p++)if(n%p===0){out.push(p);while(n%p===0)n/=p;}if(n>1)out.push(n);return out;};
const pow=(x,n,p)=>{let y=1;for(;n;n=Math.floor(n/2),x=x*x%p)if(n%2)y=y*x%p;return y;};
const rows=[];
for(let j=1;j<=18;j++)if(j%5)for(let b=-18;b<=18;b++)if((b-18*j)%50===0){
 const h=(j*j+b*b+25*(j%2))/50;
 if(h<=7)rows.push([j,b,h]);
}
if(String(rows)!=="1,18,7,2,-14,4,3,4,1,6,8,2,8,-6,2,9,12,5,11,-2,3,14,2,4,17,6,7")throw Error("height table");
let reps=0,local=0;
for(let k=1;k<=120;k++){
 const c=650*k+2,D=c*c+1,s=c+D/5;
 for(const [j,b,h] of rows){
  const a=(j*c+b)/10,l=(j+2*a)/5,trace=l%2;
  if(!Number.isInteger(a)||!Number.isInteger(l))throw Error("congruence");
  const M=2n*BigInt(a)*BigInt(s)-BigInt(l)*BigInt(D);
  if(4n*BigInt(a)**2n+M**2n+BigInt(trace)*BigInt(D)!==2n*BigInt(D)*BigInt(h))throw Error("norm");
  reps++;
  if(h<=2||h===3){
   if(gcd(a,D)!==1)throw Error("ramified");
   const split=p=>p===2?D%8===1:pow(D%p,(p-1)/2,p)===1;
   const fail=primes(a).some(split);
   if(h<=2&&!fail)throw Error("small split obstruction");
   if(h===3&&fail!==primes(a).some(p=>p!==2&&(p%5===1||p%5===4)))throw Error("norm-three criterion");
   local++;
  }
 }
}
const D=2602**2+1;
if(D!==6770405||String(primes(D))!=="5,1354081"||D!==5*1354081||String(primes(2862))!=="2,3,53")throw Error("example");
return {reps,local};
```

Archive cues: [two-bank matrix compression](https://github.com/eliottcassidy2000/math/commit/fb98aa8e6d61dbbf06ab6a37fd643b228b627d22) suggested choosing coordinates in which the integral constraints become a fixed table; [the marked unit shell](https://github.com/eliottcassidy2000/math/commit/1d17c711ad96432bc136ed07b208389c74657806) suggested retaining first-coordinate information separately from the norm inventory; [the higher-depth Fermat torsion clock](https://github.com/eliottcassidy2000/math/commit/786f33bac3204913882e3545ccff0e9cf99f5f26) suggested keeping the additional residue digit. The congruence grid is a physical arithmetic test, not a theorem transfer from the archives.
