import assert from 'node:assert/strict';
function factors(d){const p=[];for(let q=2;q*q<=d;q++)if(d%q===0){let v=0;while(d%q===0){v++;d/=q;}p.push([q,v]);}if(d>1)p.push([d,1]);return p;}
function norm(d,S){let a=1n,b=1n;const fs=factors(d);
 for(let mask=0;mask<1<<fs.length;mask++){let m=d,sgn=1;for(let j=0;j<fs.length;j++)if(mask>>j&1){m/=fs[j][0];sgn=-sgn;}let t=2n-S[m];if(sgn>0)a*=t;else b*=t;}
 assert.equal(a%b,0n);return a/b;
}
let checked=0;
for(let c=2;c<=21;c++){
 const S=[2n,BigInt(-2*c)];for(let j=2;j<=401;j++)S.push(BigInt(-2*c)*S[j-1]-S[j-2]);
 for(let d=5;d<=401;d+=2){
  const P=BigInt(factors(d).at(-1)[0]);let R=norm(d,S);assert.ok(R>P*P);
  while(R%P===0n)R/=P;assert.ok(R>1n);checked++;
 }
}
const p=61, roots=Array.from({length:p},(_,k)=>k).filter(k=>k*k%p===5);
assert.equal((35*35-5)/4,305);
assert.deepEqual(roots,[26,35]);
for(const k of roots){const a=(((-9-4*k)%p)+p)%p;
 let t=1;for(let j=1;j<=5;j++){t=t*a%p;assert.equal(t===1,j===5);}
}
console.log({checked,splitWitnessNorm:305,primitiveResiduePrime:61});
