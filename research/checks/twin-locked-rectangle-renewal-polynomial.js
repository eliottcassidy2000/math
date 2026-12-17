// Exact checks of the polynomial renewal cancellation and truncated Wiener coefficients.
let tests=0;
for(let J=2;J<=2048;J+=2){
 const p=Array(J+1).fill(0); let prev=0;
 for(let i=0;i<=J;i++){
   const expected=(i===0?2:0)-(i===J?1:0);
   p[i]=expected-prev;prev=p[i];
   if(Math.abs(p[i])>2)throw Error("coefficient bound");
 }
 if(prev!==1)throw Error("last renewal term");
 for(let i=0;i<=J+1;i++){
   const expected=(i===0?2:0)-(i===J?1:0)+(i===J+1?1:0);
   if((p[i]??0)+(p[i-1]??0)!==expected)throw Error("truncated product");
 }
 tests+=2*J+3;
}
for(let D=2n;D<=12n;D++)for(let k=2;k<=16;k++){
 const H=[1n], power=D**BigInt(k-1);
 for(let j=1;j<=100;j++)H[j]=(D-1n)*H[j-1]-(j>=k?power*H[j-k]:0n);
 // Recompute by the closed coefficient expansion  sum_m (-az^k)^m/(1-beta z)^(m+1).
 const binom=(n,j)=>{let x=1n;for(let i=1;i<=j;i++)x=x*BigInt(n-i+1)/BigInt(i);return x;};
 for(let j=0;j<=100;j++){
   let v=0n;
   for(let m=0;m*k<=j;m++){
    const t=j-m*k;
    const item=binom(t+m,m)*(D-1n)**BigInt(t)*power**BigInt(m);
    v+=m%2?-item:item;
   }
   if(H[j]!==v)throw Error("Wiener coefficient");
   tests++;
 }
}
console.log(tests+" exact polynomial and inverse-coefficient checks");
