// Companion to https://github.com/eliottcassidy2000/absolute-shtuka/blob/02a2b79880a6803d492cd1664d2cd7525bc87d86/sources/witt-strict-window-exact-annihilator-and-joint-kernels.md
// Node.js standalone. Build literal Witt addition for p=2, row depths (1,2).
// The low derivative of row (y,z) sends y -> 1 and z -> y;
// the x-row derivative sends x -> 1. The recurrence below computes all
// columns in the original monomial basis, not in the reflected basis.
const W=7, cols=[];
for(let x=0;4*x<W;x++)for(let y=0;4*x+2*y<W;y++)for(let z=0;4*x+2*y+4*z<W;z++)cols.push([x,y,z]);
const key=a=>a.join();
const pos=new Map(cols.map((a,i)=>[key(a),i]));
const bit=(a)=>{const i=pos.get(key(a));if(i===undefined)throw Error("image escaped window");return 1n<<BigInt(i);};
const dx=cols.map(([x,y,z])=>x%2?bit([x-1,y,z]):0n);
const dy=cols.map(([x,y,z])=>(y%2?bit([x,y-1,z]):0n)^(z%2?bit([x,y+1,z-1]):0n));
function apply(M,v){let w=0n;for(let i=0;i<M.length;i++)if(v>>BigInt(i)&1n)w^=M[i];return w}
function rank(V){const b=new Map();let n=0;for(let x of V){while(x){const p=x.toString(2).length;if(!b.has(p)){b.set(p,x);n++;break;}x^=b.get(p);}}return n}
const got=[cols.length,rank(dx),rank(dy),rank(dy.map(v=>apply(dx,v))),cols.length-rank(dx.map((v,i)=>v^(dy[i]<<BigInt(cols.length))))];
if(got.join()!=="8,2,5,1,2")throw Error(String(got));
console.log("dimension, two ranks, mixed rank, joint kernel:",got.join(","));
