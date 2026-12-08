// Node.js exact checks. For squares, the branch boundary is made fixed.
function g([x,y,z]){return [x,z,y]}
function f([x,y,z]){
  return x<y-z?[x+2*z,z,y-x-z]:x===y-z?[x,y,z]:
    x<2*y?[2*y-x,y,x-y+z]:[x-2*y,x-y+z,y]
}
function equal(a,b){if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify({a,b}));}
for(let N=1;N<=30000;N+=4){
  let count=0,ff=0,gg=0,tau=0;
  const root=Math.floor(Math.sqrt(N)),sq=+(root*root===N);
  for(let a=1;a<=root;a++)if(N%a===0) tau+=a*a===N?1:2;
  for(let x=1;x*x<N;x+=2){
    const v=(N-x*x)/4;
    for(let y=1;y*y<=v;y++)if(v%y===0){
      const z=v/y;
      for(const s of y===z?[[x,y,z]]:[[x,y,z],[x,z,y]]){
        count++;
        const t=f(s);
        if(t.some(a=>a<1)||t[0]**2+4*t[1]*t[2]!==N)throw Error("nonphysical");
        equal(f(t),s);
        ff+=+(JSON.stringify(t)===JSON.stringify(s));
        gg+=+(s[1]===s[2]);
      }
    }
  }
  equal(ff,Math.floor(tau/2)+sq*(root-1)/2);
  equal(count%2,gg%2);
  equal((8*gg+4*sq)%16,(4*tau+4*sq*(root-1))%16);
}
function canon(a,b,m){
  const norm=x=>(x%m+m)%m;
  const r=[];
  for(const d of [-1,1])for(const e of [-1,1])r.push(norm(d*a)*m+norm(e*b),norm(d*b)*m+norm(e*a));
  return Math.min(...r);
}
function check(m, targets, expected){
  const bags=new Map(targets.map(t=>[t,[0,new Set()]]));
  for(let a=0;a<m;a++)for(let b=0;b<m;b++){
    const r=bags.get((a*a+b*b)%m);
    if(r){r[0]++;r[1].add(canon(a,b,m));}
  }
  for(const [t,[n,S]] of bags)equal([n,S.size],expected(t));
}
for(const p of [3,5,7,11,13,17,19,23,29,31,41,73]){
  const R=Array(p).fill(0);
  for(let a=0;a<p;a++)R[a*a%p]++;
  check(p,[...Array(p-1)].map((_,i)=>i+1),t=>{
    const n=p-(p%4===1?1:-1);
    return [n,(n+2*R[t]+2*R[t*((p+1)/2)%p])/8];
  });
}
for(let k=3;k<=8;k++){
  const m=1<<k;
  check(m,[...Array(m/4)].map((_,i)=>4*i+1),t=>[2*m,m/4+(t%8===1?2:0)]);
}
const Q=[1,1,1,0],J=[1,1,1,2],I=[0,1,2,0],E=[1,0,0,1];
function mm([a,b,c,d],[e,f,g,h]){
  return [(a*e+b*g)%3,(a*f+b*h)%3,(c*e+d*g)%3,(c*f+d*h)%3];
}
function regular(gens) {
  const group=new Set([E.join("")]);
  for(const x of group)for(const g of gens)group.add(mm(g,[...x].map(Number)).join(""));
  equal(group.size,8);
  equal(new Set([...group].map(x=>x[0]+x[2])).size,8);
}
regular([Q]);regular([I,J]);
console.log("Zagier, finite norm fibres and the two regular actions checked.");
