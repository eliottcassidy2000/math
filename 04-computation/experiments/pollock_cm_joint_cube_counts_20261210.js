// Exact Eisenstein Jacobi sums and direct distinct-orbit counts at N=0.
const out=[];
for(let p=5;p<=157;p++){
  if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,a)=>a+2).some(d=>p%d===0))continue;
  const mod=a=>((a%p)+p)%p;
  function pow(a,n){let y=1;while(n){if(n%2)y=y*a%p;a=a*a%p;n=Math.floor(n/2);}return y;}
  const chi=x=>mod(x)===0?0:pow(mod(x),(p-1)/2)===1?1:-1;
  const counts=Array(p).fill(0);
  for(let a=1;a<p/2;a++)for(let b=a+1;b<p/2;b++)for(let c=b+1;c<p/2;c++){
    if((a*a+b*b+c*c)%p===0){const z=a*b*c%p;counts[z]++;counts[p-z]++;}
  }
  let vals=[];
  const eps=chi(-1),I=eps===1?6:0, rep=chi(-2)===1;
  if(p%3===2){
    const z=(p+1-I-(rep?12:0))/24;
    if(counts.slice(1).some(x=>x!==z))throw Error("inert mismatch");
    vals=[z];
  }else{
    let w=2;while(pow(w,(p-1)/3)===1)w++;
    let om=pow(w,(p-1)/3), psi=a=>[1,om,om*om%p].indexOf(pow(mod(a),(p-1)/3));
    const units=[[1,0],[0,1],[-1,-1]];
    const add=([a,b],[c,d])=>[a+c,b+d];
    function rot([a,b],k){while(k--)[a,b]=[-b,a-b];return[a,b];}
    const re2=([a,b])=>2*a-b;
    let J0=[0,0],J=[0,0];
    for(let a=2;a<p;a++){
      J0=add(J0,units[(psi(a)+psi(1-a))%3]);
      J=add(J,units[psi(a)].map(x=>x*chi(1-a)));
    }
    const V=rot(J0,psi(4)),[x,y]=J0;
    if(V.join()!==J.join()||x*x-x*y+y*y!==p||(x+1)%3||y%3)throw Error("Jacobi identities");
    if(J0.map(v=>(v+2*p)%2).join()!==units[(3-psi(4))%3].map(v=>(v+2*p)%2).join())throw Error("mod2 Jacobi");
    vals=units.map((_,t)=>(p+1-I-((t===0&&rep)?36:0)+re2(rot(J,t))+3*eps*re2(rot(J,(3-t)%3)))/24);
    for(let q=1;q<p;q++)if(counts[q]!==vals[(psi(q)-psi(4)+3)%3])throw Error("split mismatch");
  }
  if([5,11,17,23,97,103,109].includes(p))out.push({p,eps,vals});
}
console.log(JSON.stringify(out));
