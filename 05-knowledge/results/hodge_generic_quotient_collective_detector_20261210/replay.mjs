const edges=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)edges.push([i,j]);
function w(u,v){return edges.reduce((s,[i,j],k)=>s^((((u>>i&v>>j)^(u>>j&v>>i))&1)<<k),0);}
function span(G){let S=[0];for(const g of G) S=[...S,...S.map(s=>s^g)];return S;}
function rk(A){let R=[];for(let z of A)while(z){let i=31-Math.clz32(z);if(!R[i]){R[i]=z;break;}z^=R[i];}return R.filter(Boolean).length;}
function parity(z){let q=0;while(z){q^=1;z&=z-1;}return q;}
const D=new Set();for(let u=1;u<64;u++)for(let v=1;v<64;v++)if(u!==v)D.add(w(u,v));
const families=[
 [[w(1,2),w(4,8),w(1|4,2|8)],3,512,12],
 [[w(1,2),w(4,8),w(1|4,16)],3,512,12],
 [[w(1,2),w(1,4),w(1,8)^w(2,4)],3,512,11],
 [[w(1,2),w(1,4),w(1,8),w(2,4)],11,512,11],
 [[w(1,2)^w(4,8)],0,320,14],
];
for(const [G,want,flag,nullity] of families){
 const c=span(G).filter(x=>D.has(x)).length;
 const Z=[...D].filter(x=>G.every(g=>!parity(x&g)));
 if(c!==want||D.size-Z.length!==flag||rk(Z)!==nullity)throw Error("wrong signature");
 console.log({simple:c,flags:flag,invisibleSpan:nullity});
}
