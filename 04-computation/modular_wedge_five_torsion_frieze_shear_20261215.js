const w=(x,y,n)=>{const f=z=>{const r=(z%n+n)%n;return Math.min(r,n-r)};return [f(x),f(y)].sort((a,b)=>a-b).join(",")};
const g=(x,y,n)=>Math.min(x*n+y,((n-x)%n)*n+(n-y)%n);
let checked=0,collisions=0;
for(let n=3;n<=103;n+=2){
 const b1=new Map(),b2=new Map(), bad=new Set();
 for(let x=0;x<n;x++)for(let y=0;y<n;y++){
  const z=g(x,y,n),a=w(x,y,n), k1=a+";"+w(x+y,y,n),k2=a+";"+w(x+2*y,y,n);
  if(b2.has(k2)&&b2.get(k2)!==z)throw Error("double shear collision");
  if(b1.has(k1)&&b1.get(k1)!==z)bad.add(k1);
  b1.set(k1,z);b2.set(k2,z);checked++;
 }
 if(bad.size!==(n%5===0?1:0))throw Error("wrong number of bad fibers " + n + ": " + bad.size);
 collisions+=bad.size;
}

console.log({checked,collisions});
