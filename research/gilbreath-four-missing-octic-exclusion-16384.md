# Four missing blocks cannot kill degree eight through width 16,384

The [septic witness at width 8192](https://github.com/eliottcassidy2000/math/blob/27f0365c40dbfd4ca03dc03eddac4b4c0b0786cc/research/gilbreath-four-missing-blocks-exact-septic-onset-8192.md) raises the question of degree eight. No minimum-price row with exactly four missing singleton blocks can kill degree eight through width **16,384**. At width 8192 the maximum is thus precisely seven. This is a finite obstruction, not a proof about prime-gap heights.

Use the same missing indices Z={a,a+x,a+z,a+x+z}, endpoint signs positive and interior signs negative. Put c(i)=2i−2a−x−z, and let A_j and B_j be moments in this doubled centered coordinate on the missing and surviving blocks. Expanding the [quotient identity](https://github.com/eliottcassidy2000/math/blob/3061111a3c466571f441b0f731878a9db82d754e/research/gilbreath-four-missing-blocks-quintic-onset-sextic-cutoff.md) at z=e^t through degree six (after removing the fixed double zero) gives
```
B_5 = (8 A_6 + 5 A_4 − 2xz)/12.
```
In detail the centered generating functions use exp(2c(i)t); the coefficient of t^6 on the surviving side is (2/15)B_5−B_3/18+B_1/120. The already-required lower equations are B_3=A_4/2+xz/2 and B_1=16xz, which yield the formula. Thus degree eight fixes the fourth power sum V=Σj^4 of the reversed full-pair indices, after the earlier equations fix r and S=Σj,Q=Σj²,U=Σj³. For the full pair at j use the fifth-moment difference
```
Delta_5(j)=(4j+q+2)^5−(4j+q)^5, q=−2a−x−z.
```
Its leading coefficient is 2560, so subtracting the known lower terms in the signed ledger must leave a multiple of 5120. In addition V−Q≡0 mod 12 for any set of integer indices. These tests suffice to rule out all residual candidates. No candidate's actual flip set need be searched.

## Exact replay

The code uses the earlier necessary gap and distinct-index sum bounds, and keeps the fourth and fifth moment numerators as BigInts. The ordinary integer formulas through degree three are within the exact Number range at these widths. The second histogram column counts passes through the cubic index congruence; it gives 1,808 at width 8192 and 13,464 at width 16,384. The third column is zero everywhere. This is a one-sided certificate: these intermediate survivors need not be actual septic rows.

```js
function check(b) {
 const hist={};let all=0;for(let x=1;(8*x-2)*(x+1)<=b;x++)for(let z=x+1;z<=Math.floor(b/(8*x-2));z++){
 if(x*z%4)continue;
 for(let a=0;a<2*b-x-z;a++){const q=-2*a-x-z,Z=[a,a+x,a+z,a+x+z],E=[...new Set(Z.map(i=>i>>1))],lone=E.flatMap(j=>Z.includes(2*j)!==Z.includes(2*j+1)?[Z.includes(2*j)?2*j+1:2*j]:[]),n=b-E.length,
 ss=b*(b-1)/2-E.reduce((s,j)=>s+j,0),qq=b*(b-1)*(2*b-1)/6-E.reduce((s,j)=>s+j*j,0),tt=(b*(b-1)/2)**2-E.reduce((s,j)=>s+j**3,0), d2=4*q+4,d3=6*q*q+12*q+8,d4=8*q**3+24*q*q+32*q+16,e4=96*q*q+192*q+128,c=i=>2*i+q,
 F2=16*ss+d2*n,F3=96*qq+48*(q+1)*ss+d3*n,F4=512*tt+384*(q+1)*qq+e4*ss+d4*n,goal=Z.reduce((s,i,j)=>s+[1,-1,-1,1][j]*c(i)**4,0)+2*x*z;
 for(let mask=0;mask<(1<<lone.length);mask++){if(mask.toString(2).replaceAll("0","").length!==lone.length/2)continue;const L=k=>lone.reduce((s,i,j)=>s+((mask>>j&1)?1:-1)*c(i)**k,0);
 const r=(2*n+L(1)-16*x*z)/4;if(r%1||r<0||r>n)continue;
 const S=(F2+L(2)-2*d2*r)/32;if(S%1||S<r*(r-1)/2||S>r*(2*b-r-1)/2)continue;
 const Q=(F3+L(3)-goal-2*d3*r-96*(q+1)*S)/192;if(Q%1||Q<S||(Q-S)%2||Q*r<S*S||Q>(b-1)*S)continue;
 const U0=512n*BigInt(tt)+384n*BigInt(q+1)*BigInt(qq)+BigInt(e4)*BigInt(ss)+BigInt(d4)*BigInt(n)+BigInt(L(4))-768n*BigInt(q+1)*BigInt(Q)-2n*BigInt(e4)*BigInt(S)-2n*BigInt(d4)*BigInt(r); const U=U0/1024n;const k=x+','+z;hist[k]??=[0,0,0];hist[k][0]++;if(U0%1024n===0n&&(U-BigInt(S))%6n===0n){hist[k][1]++;all++;
 const aa=Z.reduce((t,i,j)=>t+BigInt([1,-1,-1,1][j])*BigInt(c(i))**6n,0n);
 const aa4=Z.reduce((t,i,j)=>t+BigInt([1,-1,-1,1][j])*BigInt(c(i))**4n,0n);
 const rhs=8n*aa+5n*aa4-2n*BigInt(x*z);
 if(rhs%12n) continue;
 const B=BigInt(b), qq0=BigInt(q);

 const g0=10n*qq0**4n+40n*qq0**3n+80n*qq0**2n+80n*qq0+32n;
 const g1=160n*qq0**3n+480n*qq0**2n+640n*qq0+320n;
 const g2=960n*qq0**2n+1920n*qq0+1280n;
 const g3=2560n*(qq0+1n);
 const f4=(B-1n)*B*(2n*B-1n)*(3n*B*B-3n*B-1n)/30n-E.reduce((s,j)=>s+BigInt(j)**4n,0n);
 const F5=2560n*f4+g3*BigInt(tt)+g2*BigInt(qq)+g1*BigInt(ss)+g0*BigInt(n);
 const num=F5+BigInt(L(5))-rhs/12n-2n*(g3*BigInt(U)+g2*BigInt(Q)+g1*BigInt(S)+g0*BigInt(r));
 if(num%5120n|| (num/5120n-BigInt(Q))%12n)continue;
 hist[k][2]++;}
 }
 }}
 return {b,all,hist};
}
for(const [b,n] of [[1024,1808],[2048,13464]]){
 const x=check(b);
 if(x.all!==n||Object.values(x.hist).some(v=>v[2]))throw Error(JSON.stringify(x));
}
```

Every smaller dyadic width at least 8192 with a degree-eight row would extend to width 16,384: append groups of 32 full positive pairs with Thue–Morse orientation signs. The fixed factor of order four and the sign factor of order five kill through degree eight, adding no missing blocks. Widths below 8192 already fail for degree seven.
