
const assert=(s,m)=>{if(!s)throw Error(m);};
const mod=(x,p)=>(x%p+p)%p;
const pts=[[0n,0n],[2n,0n],[1n,1n],[1n,-1n]];
const graph=P=>{let E=[];for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++){let [x,y]=P[i],[u,v]=P[j];if((x-u)**2n+3n*(y-v)**2n===4n)E.push([i,j]);}return E;};
function palette(E){let R=new Set();for(let ix=0;ix<81;ix++){let x=ix,c=[];for(let i=0;i<4;i++){c.push(x%3);x=Math.floor(x/3);}
 if(E.every(([i,j])=>c[i]!==c[j]))R.add(c[2]+','+c[3]);
 }return R;
}
const before=palette(graph(pts));
assert(before.size===3&&[0,1,2].every(i=>before.has(i+','+i)),'diamond');
for(let b=0n;b<=30n;b++){
 const shear=pts.map(([x,y])=>[x+(2n<<b)*(3n*y*y-3n),y]);
 assert(shear[2].join(',')===pts[2].join(',')&&shear[3].join(',')===pts[3].join(','),'pins');
 assert(graph(shear).length===1&&palette(graph(shear)).size===9,'shear palette');
}
function G(M,x,y,z){
 // Evaluate M^{-1} diag(1/2,1,1) (F_3,F_2,F_1)(M X) with integral coefficients.
 const U=1n+M*M*x*y, V=4n+3n*M*M*x*y;
 return [x-3n*(M*M/2n)*x*x*y-(M**3n/2n)*x**3n*z,
 y+3n*M*x*U*U*z+3n*M*M*x*y*y*V,
 U**3n*z+M*y*y*U*V];
}
const M=30n;
for(let q of [8n,9n,25n]){
  let im=new Set();
  for(let x=0n;x<q;x++)for(let y=0n;y<q;y++)for(let z=0n;z<q;z++)im.add(G(M,x,y,z).map(a=>mod(a,q)).join(','));
  assert(BigInt(im.size)===q**3n,'permutation '+q);
}
for(let p of [7n,11n,13n,17n,19n,23n,29n,31n]){
 let inv=1n;while(mod(4n*M*inv,p)!==1n)inv++;
 const xs=[[0n,0n,-inv],[4n*inv,-6n*inv,26n*inv],[-4n*inv,6n*inv,26n*inv]];
 assert(new Set(xs.map(P=>P.map(a=>mod(a,p)).join(','))).size===3,'distinct');
 assert(new Set(xs.map(P=>G(M,...P).map(a=>mod(a,p)).join(','))).size===1,'collision mod '+p);
}
console.log('Diamond: 3 versus 9 pinned extensions. Normalized three-dimensional example: passes 8,9,25, fails eight tested outside primes.');
