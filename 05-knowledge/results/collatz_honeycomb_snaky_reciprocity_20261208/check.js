// Exact checks of the finite honeycomb, ternary address map, and signed wedge.
function eq(a,b){if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify({a,b}));}
const mod=(x,m)=>(x%m+m)%m;
const C=[[0,0],[1,0],[0,1]];
let endpoints=0,simple=0,total=0;
function draw(x,y,shore,prev,j,seen){
 if(j===5){total++;simple+=+(seen.size===6);
   endpoints+=+C.some(([a,b])=>x===a&&y===b);return;}
 for(let i=0;i<3;i++)if(i!==prev){
   const [a,b]=C[i],xx=x+(shore?-a:a),yy=y+(shore?-b:b);
   const S=new Set(seen);S.add([xx,yy,1-shore].join());
   draw(xx,yy,1-shore,i,j+1,S);
 }
}
draw(0,0,1,0,1,new Set(["0,0,0","0,0,1"]));
eq([total,simple,endpoints],[16,16,2]);

function menu(n){
 return [2,3,4,5,6,7].filter(a=>{const x=(1n<<BigInt(a))*n;
   return x%3n===1n&&x%9n!==1n;});
}
for(let r=1;r<=5;r++){
 const M=3**(r+1),states=new Map();
 for(let x=1;x<M;x++)if(x%3){
   let n=BigInt(x);if(n<5n||n%2n===0n)n+=BigInt(M)*(n%2n===0n?1n:2n);
   function play(y,w){
     if(w.length===r){
       const k=w.join("");
       if(!states.has(k))states.set(k,[]);
       states.get(k).push([x,Number(y%3n)]);return;
     }
     const A=menu(y);eq(A.length,2);
     for(const a of A)play(((1n<<BigInt(a))*y-1n)/3n,[...w,a]);
   }
   play(n,[]);
 }
 eq(states.size,6**r);
 for(const S of states.values()){
   eq(S.map(x=>x[1]).sort(),[1,2]);
   eq(S[0][0]%(M/3),S[1][0]%(M/3));
 }
}
for(const m of [3,5,7,9,11,13,15,17,19,21,25,27,35,49])for(let N=1;N<m;N++){
 let a=0,b=0,common=0;
 for(let x=0;x<m;x++)for(let y=0;y<m;y++){
   a+=+(mod(x*y,m)===N);
   b+=+(mod(x*x+y*y,m)===N);
   common+=+(mod(x*(x+4*y),m)===N);
 }
 eq(a,common);
 if([3,5,7,11,13,17,19].includes(m))eq([a,b],[m-1,m-(m%4===1?1:-1)]);
}
function chi(a,p){for(let x=1;x<p;x++)if(x*x%p===a%p)return 1;return -1;}
for(const p of [3,5,7,11,13,17,19,23,29,31])for(const q of [3,5,7,11,13,17,19,23,29,31])if(p!==q){
 let A=0,B=0;for(let i=1;i<=((p-1)/2);i++)A+=Math.floor(q*i/p);
 for(let i=1;i<=((q-1)/2);i++)B+=Math.floor(p*i/q);
 eq([(-1)**A,(-1)**B,A+B],[chi(q,p),chi(p,q),(p-1)*(q-1)/4]);
}
console.log("Turn counts, 3-adic word cylinders, and modular walls checked.");
