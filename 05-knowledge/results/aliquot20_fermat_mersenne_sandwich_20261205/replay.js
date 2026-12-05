// node replay.js
const assert=require('node:assert/strict');

function pow(a,e,n){let y=1n;for(;e;e>>=1n,a=a*a%n)if(e&1n)y=y*a%n;return y}
const vals=[];for(let idx=2n;idx<=8n;idx++){
 const F=(1n<<(1n<<idx))+1n,E=(F-1n)/2n,C=((F-2n)**2n+1n)/2n;
 const r=pow(20n,E,F);
 vals.push([String(idx),String(F),String(r),r===F-1n,r===pow(5n,E,F),r===pow(C,E,F)]);
}

function s(n){let h=0;for(let d=1;d*d<=n;d++)if(n%d===0){h+=d;if(d*d!==n)h+=n/d}return h-n}
assert.deepEqual([20,28,36].map(s),[22,28,55]);
assert.deepEqual([6,10,136,32896].map(n=>s(n)-n),[0,-2,-2,-2]);
assert.deepEqual(vals.map(v=>v.slice(3)),[[true,true,true],[true,true,true],[true,true,true],[false,true,true],[false,true,true],[false,true,true],[false,true,true]]);
assert.equal(vals[3][2],'3484838166');
for(let j=2n;j<=8n;j++){
 const d=1n<<(1n<<(j-1n)),P=d*d+1n,E=(P-1n)/2n;
 let k=1n;while((1n+k*P)%5n)k++;
 const z=(3n+4n*d)*(1n+k*P)/5n;
 assert.equal(pow(z,E,P)===P-1n,j<=4n);
}
console.log('Verified the aliquot values and the three equivalent Fermat tests on the displayed rungs.');
