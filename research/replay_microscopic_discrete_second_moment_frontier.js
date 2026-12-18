"use strict";
const A=require("node:assert/strict");
let checks=0;
for(let a=2n;a<=180n;a++) for(let j=0n;j<10n;j++){
  // b=2/3, delta=1/100, h=a+j/10.
  const H=10n*a+j,D=10n*(3n*H-20n),N=3n; // P=N/D
  // K from mixture, on denominator 30D.
  const K=20n*(D-N)+3n*N*((10n-j)*a*a+j*(a+1n)**2n);
  // K=b+(2a+1)delta - (a(a+1)-2ab)P, clear 300D.
  A.equal(10n*K,200n*D+3n*(2n*a+1n)*D-100n*N*(3n*a*(a+1n)-4n*a));
  // K-B=delta^2/P + (b^2-b+xi)P, denominator 90000D.
  A.equal(3000n*K-61200n*D,3n*D*D+100n*N*(-200n+9n*j*(10n-j)));
  for(let r=-3n;r<=4n;r++){
    const m=a+r;if(m<0n) continue;
    A.equal(m*m-((2n*a+1n)*m-a*(a+1n)),r*(r-1n));
    A.equal(r*(r-1n)===0n,r===0n||r===1n);checks++;
  }
}
console.log(checks+" exact supporting-chord and phase checks");
