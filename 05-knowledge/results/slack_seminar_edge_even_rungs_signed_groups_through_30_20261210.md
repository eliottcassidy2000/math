# A nonsplit odd-cycle prime separates the even edge signs

The even-rung sign test does not need all unsigned roots in the residue field. Let the unsigned polynomial be monic integral of degree \(n\) and have global group \(S_n\). Suppose at a good prime \(p\) its reduction is squarefree with no zero root, and:

1. Every irreducible factor degree is odd.
2. The product of the unsigned roots is a nonsquare modulo \(p\).
3. At least one linear factor has a nonzero square root value (a root that is a square in \(\mathbf F_p^\times\)).

Then the signed polynomial has full group \(B_n\). To see this, write a Frobenius lift as a signed permutation. Its total sign is the quadratic character of the root product, since the product of the chosen signed square roots is a square root of the unsigned product. Raise Frobenius to the least common multiple of the residual degrees. That exponent is odd and kills the axis permutation, leaving a pure sign of odd weight. The square linear root supplies a fixed sign, so its sign vector is not all ones. Conjugating its vector by the unsigned \(S_n\), and subtracting a conjugate that exchanges one flipped and one unflipped coordinate, yields every two-coordinate sign flip. Those generate the even-weight space; the original odd vector completes the sign kernel.

## Exact certificates through rung 30

In the \(h=2u\) coordinate, remove the permanent zero, then the unsigned monic degree-\(n\) even polynomial for rung \(2n+2\) is
\[
F_n(T)=\sum_{k=0}^{n}(-1)^{n-k}\frac{(2n+1)!}{(2k+1)!}
                 \prod_{j=0}^{k-1}\big(T-(2j+1)^2\big).
\]
The first three prime columns certify the unsigned \(S_n\): an irreducible reduction, a linear factor plus a degree-\(n-1\) factor, and a cycle type whose suitable odd power leaves only a transposition. The last three columns certify the sign test. Entries in the final column are nonsquares.

| Even rung | Irreducible | \((1,n-1)\) | Transposition prime and degrees | Sign prime and degrees | Square linear root | Root product |
|---:|---:|---:|---|---|---:|---:|
| 14 | 19 | 17 | 37: 1+2+3 | 11: 1+1+1+1+1+1 | 1 | 2 |
| 16 | 47 | 53 | 11: 1+1+1+1+1+2 | 13: 1+1+1+1+1+1+1 | 1 | 11 |
| 18 | 41 | 29 | 11: 1+1+1+1+1+1+2 | 73: 1+1+1+5 | 69 | 63 |
| 20 | 23 | 59 | 31: 1+1+2+5 | 13: 1+1+1+1+1+1+3 | 1 | 8 |
| 22 | 37 | 79 | 17: 1+1+1+1+1+1+1+1+2 | 19: 1+1+1+1+1+1+1+1+1+1 | 1 | 2 |
| 24 | 73 | 89 | 19: 1+1+1+1+1+1+1+1+1+2 | 13: 1+1+1+1+1+1+1+1+3 | 1 | 7 |
| 26 | 59 | 43 | 29: 2+3+7 | 179: 1+11 | 14 | 104 |
| 28 | 59 | 37 | 23: 1+1+1+1+1+1+1+1+1+1+1+2 | 17: 1+1+1+1+1+1+1+1+5 | 1 | 3 |
| 30 | 37 | 31 | 23: 1+1+1+1+1+1+1+1+1+1+1+1+2 | 17: 1+1+1+1+1+1+1+1+1+5 | 1 | 5 |

In particular, rung 26 uses prime 179, with one unsigned linear factor and one irreducible factor of degree 11. Frobenius raised to the eleventh power has odd sign and fixes the sign of the linear root 14. The higher-degree factor is useful; it need not be split. The prime need not divide the norm.

## Replay

The factor routine checks squarefreeness, then computes factor counts using degrees of \(\gcd(F,X^{p^j}-X)\). The three unsigned certificates and the square/nonsquare conditions can all be checked without factoring number-field elements.

~~~js
const checks=[[6,[19,[6]],[17,[1,5]],[37,[1,2,3]],[11,[1,1,1,1,1,1],1,2]],[7,[47,[7]],[53,[1,6]],[11,[1,1,1,1,1,2]],[13,[1,1,1,1,1,1,1],1,11]],[8,[41,[8]],[29,[1,7]],[11,[1,1,1,1,1,1,2]],[73,[1,1,1,5],69,63]],[9,[23,[9]],[59,[1,8]],[31,[1,1,2,5]],[13,[1,1,1,1,1,1,3],1,8]],[10,[37,[10]],[79,[1,9]],[17,[1,1,1,1,1,1,1,1,2]],[19,[1,1,1,1,1,1,1,1,1,1],1,2]],[11,[73,[11]],[89,[1,10]],[19,[1,1,1,1,1,1,1,1,1,2]],[13,[1,1,1,1,1,1,1,1,3],1,7]],[12,[59,[12]],[43,[1,11]],[29,[2,3,7]],[179,[1,11],14,104]],[13,[59,[13]],[37,[1,12]],[23,[1,1,1,1,1,1,1,1,1,1,1,2]],[17,[1,1,1,1,1,1,1,1,5],1,3]],[14,[37,[14]],[31,[1,13]],[23,[1,1,1,1,1,1,1,1,1,1,1,1,2]],[17,[1,1,1,1,1,1,1,1,1,5],1,5]]];
function factors(L,p){
 const z=x=>(x%p+p)%p, inv=[0,1];for(let i=2;i<p;i++)inv[i]=z(-Math.floor(p/i)*inv[p%i]); const trim=a=>{while(a.length&&a.at(-1)===0)a.pop();return a;};
 const modpoly=(a,b)=>{a=a.slice();while(a.length>=b.length){const s=z(a.at(-1)*inv[b.at(-1)]),j=a.length-b.length;for(let i=0;i<b.length;i++)a[j+i]=z(a[j+i]-s*b[i]);trim(a);}return a;};
 const gcd=(a,b)=>b.length?gcd(b,modpoly(a,b)):a;
 const multiply=(a,b)=>{if(!a.length||!b.length)return [];const c=Array(a.length+b.length-1).fill(0);a.forEach((v,i)=>b.forEach((w,j)=>c[i+j]=z(c[i+j]+v*w)));return trim(c)};
 const f=trim(L.map(c=>Number(BigInt(c)%BigInt(p))).map(z)),d=f.length-1;if(d!==L.length-1||gcd(f,trim(f.slice(1).map((c,i)=>z(c*(i+1))))).length>1)return null;
 const pow=(a,n)=>{let res=[1];while(n){if(n&1)res=modpoly(multiply(res,a),f);n>>=1;if(n)a=modpoly(multiply(a,a),f);}return res;};
 let x=[0,1],cts=[0],ans=[];for(let i=1;i<=d;i++){x=pow(x,p);const g=x.slice();while(g.length<2)g.push(0);g[1]=z(g[1]-1);let c=gcd(f,trim(g)).length-1;for(let j=1;j<i;j++)if(i%j===0)c-=j*cts[j];cts[i]=c/i;for(let j=0;j<cts[i];j++)ans.push(i);}return ans;
}
const fact=[1n]; for(let i=1;i<=29;i++) fact[i]=fact[i-1]*BigInt(i);
function edge(n){
  const f=Array(n+1).fill(0n);let B=[1n];
  for(let k=0;k<=n;k++){
    const c=BigInt((-1)**(n-k))*fact[2*n+1]/fact[2*k+1];
    B.forEach((b,j)=>f[j]+=b*c);
    const D=Array(B.length+1).fill(0n), t=BigInt((2*k+1)**2);
    B.forEach((b,j)=>{D[j]-=t*b;D[j+1]+=b;}); B=D;
  }
  return f.map(String);
}
for(const [n,a,b,c,sign] of checks){
  const f=edge(n);
  for(const [p,type] of [a,b,c,sign])
    if(String(factors(f,p))!==String(type)) throw Error("factor type");
  const [p,type,x,norm]=sign, q=BigInt(p);
  const z=y=>Number((y%q+q)%q);
  const squares=new Set(Array.from({length:(p-1)/2},(_,i)=>(i+1)**2%p));
  if(type.some(d=>d%2===0) || !squares.has(x) ||
     z(f.reduceRight((a,c)=>a*BigInt(x)+BigInt(c),0n))!==0 ||
     norm!==z(BigInt(f[0])*BigInt((-1)**n)) || !norm || squares.has(norm))
    throw Error("sign certificate");
}
console.log("Nine full signed even groups certified");
~~~
