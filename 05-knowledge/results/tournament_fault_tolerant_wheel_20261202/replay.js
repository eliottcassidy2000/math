const check=b=>{if(!b)throw Error("replay failed");};
const mod=(x,q)=>(x%q+q)%q;
function triples(q,shifts){
 const out=[];for(const s of shifts)for(let x=0;x<q;x++)for(let y=0;y<q;y++){let z=mod(s-x-y,q);out.push([x*q+y,q*q+y*q+z,2*q*q+z*q+x]);}return out;
}
function components(n,edges,a=-1,b=-1){
 const p=Int32Array.from({length:n},(_,i)=>i);let c=n;
 function root(i){while(p[i]!==i){p[i]=p[p[i]];i=p[i];}return i;}
 function join(i,j){i=root(i);j=root(j);if(i!==j){p[i]=j;c--;}}
 for(let i=0;i<edges.length;i++)if(i!==a&&i!==b){const [u,v,w]=edges[i];join(u,v);join(v,w);}return c;
}
for(let q=3;q<=9;q++){
 const n=3*q*q,edges=triples(q,[0,1,2]);let tests=0;
 for(let a=0;a<edges.length;a++)for(let b=a+1;b<edges.length;b++){check(components(n,edges,a,b)===1);tests++;}
 const deg=Array(n).fill(0);edges.forEach(e=>e.forEach(i=>deg[i]++));check(deg.every(d=>d===3));
 console.log({q,blocks:edges.length,tests});
}
for(const [q,S,c] of [[9,[0,3,6],9],[8,[1,3,7],4],[10,[0,4,5],1],[12,[2],144]])check(components(3*q*q,triples(q,S))===c);
