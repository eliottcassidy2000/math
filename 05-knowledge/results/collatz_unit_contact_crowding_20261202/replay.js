const a=(x)=>{let out=[];for(let k=1;k<=6;k++){let t=(1n<<BigInt(k))*x-1n;if(t%3n===0n&&(t/3n)%3n!==0n)out.push([t/3n,k]);}return out;};
function shortcut(n){return (n%2n===0n?n:3n*n+1n)/2n;}
function check(ok){if(!ok)throw Error("replay failed");}
for(const x of [1n,5n,7n,11n,13n,17n]){let b=a(x);check(b.length===2); console.log("mod 18",String(x),b.map(([y,k])=>[String(y%3n),k]));}
let layer=[[5n,0]], all=new Set([5n]); 
for(let r=1;r<=16;r++){let next=[];for(let [x,d] of layer)for(let [y,k] of a(x)){check(!all.has(y));all.add(y);let z=y;for(let i=0;i<k;i++)z=shortcut(z);check(z===x);next.push([y,d+k]);}layer=next;check(layer.length===2**r);check(layer.every(([_,d])=>d<=6*r));if(r%4===0)console.log(r,layer.length,Math.max(...layer.map(x=>x[1])));}
