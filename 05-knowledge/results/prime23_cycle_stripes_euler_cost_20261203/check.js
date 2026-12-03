const assert=require("node:assert/strict");
const mod=(a,m)=>(a%m+m)%m;
let p=23n,r=13n,t=1n,m=0n;do{t=mod(t*r,p);m++;}while(t!==1n);
assert.equal(m,11n);assert.equal(mod(35n**11n-8n**11n,529n),506n);
const g=(x,p)=>mod((x*x-29n)*((3n*p+1n)/4n),p);
// For 23, inverse of 4 is (p+1)/4; for 529 it is (3p+1)/4.
assert.deepEqual([0n,10n,12n].map(x=>mod((x*x-29n)*6n,23n)),[10n,12n,0n]);
const C=x=>x*x*x+x*x-41n*x+23n;
const K=x=>x*x*x-x-1n;
assert.deepEqual([...Array(23).keys()].filter(x=>C(BigInt(x))%23n===0n),[0,10,12]);
for(let t=0n;t<p;t++)assert.equal(mod(K(t)-(t-3n)*(t-10n)**2n,p),0n);
assert.equal(41n**2n-4n*(-41n)**3n-4n*23n-27n*23n**2n+18n*(-41n)*23n,496n**2n);
for(const root of [1n,-1n,23n,-23n])assert.notEqual(C(root),0n);
const seen=new Set(), cycles=[];
for(let x=0n;x<529n;x++)if([-7n,5n,-1n].some(z=>mod(x-z,p)===0n)&&!seen.has(x)){
 let y=x,c=[];
 do{assert.ok(!seen.has(y));seen.add(y);c.push(Number(y));y=g(y,529n);}while(y!==x);
 cycles.push(c);
}
assert.deepEqual(cycles.map(c=>c.length),[3,33,33]);
assert.ok(cycles[1].includes(16)&&cycles[2].includes(22));
const touches=d=>Array.from({length:7},(_,i)=>1+d/(i+1)).filter(x=>x%23===0);
assert.deepEqual([420,840,1260].map(touches),[[],[],[253]]);
// Exact comparisons in Q(sqrt(5)), using a verified rational enclosure of alpha.
const D=10n**14n, l=38196601125010n, u=l+1n;
assert.ok((3n*D-2n*l)**2n>5n*D*D&&(3n*D-2n*u)**2n<5n*D*D);
const sub=([a,b],[c,d])=>[a-c,b-d], add=([a,b],[c,d])=>[a+c,b+d];
function cmp(x,y){const [a,b]=sub(x,y);if(!a&&!b)return 0;
 const L=BigInt(a)*D+BigInt(b)*(b>0?l:u),U=BigInt(a)*D+BigInt(b)*(b>0?u:l);
 if(L>0n)return 1;if(U<0n)return -1;throw Error("Need finer enclosure");
}
const zero=[0,0],one=[1,0],ph=[-8,23], cut=[zero,[1,-2],[1,-1]];
function wrap(f){while(cmp(f,zero)<0)f=add(f,one);while(cmp(f,one)>=0)f=sub(f,one);return f;}
function col(f){f=wrap(f);return cmp(f,cut[1])<0?"B":cmp(f,cut[2])<0?"C":"A";}
const points=cut.flatMap(x=>[x,wrap(sub(x,ph)),wrap(sub(sub(x,ph),ph))]).sort(cmp);
let total=zero, stripes=[];
for(let i=0;i<points.length;i++){
 const a=points[i],b=points[i+1]??one;
 // At a cut col uses left-inclusive intervals, i.e. the interval directly to the right.
 const w=col(a)+col(add(a,ph))+col(add(add(a,ph),ph));
 if(new Set(w).size===3){stripes.push([w,a,b]);total=add(total,sub(b,a));}
}
assert.deepEqual(stripes,[["BAC",[0,0],[18,-47]],["CBA",[1,-2],[18,-46]],["ACB",[1,-1],[19,-48]]]);
assert.deepEqual(total,[53,-138]);
console.log("Cyclotomic, 23-adic, and exact Fibonacci interval checks passed.");
