/* Replay polynomial dyadic wire routing and depth-four clause gadget. */
function encode(clauses,v){
 const m=clauses.length, N=5*m+v, pin=[];
 let R=2;while(R/2<N)R*=2;const B=2*R;
 const base=(l,c)=>B*l+c;
 function edge(a,b) {const t=Math.abs(a-b);if(!t||(t&(t-1)))throw Error("nondyadic");pin.push([Math.min(a,b),t,1]);}
 function bitpath(a,b){const out=[a];while(a!==b){const k=(a^b)&(-(a^b));a^=k;out.push(a);}return out;}
 function path(a){for(let i=1;i<a.length;i++)edge(a[i-1],a[i]);return a.length-1;}
 const wires=[];
 for(let j=0;j<m;j++){
  const i=5*j;
  pin.push([i,0,2],[i+4,0,0],[i,4,0]);
  for(let k=0;k<3;k++){
   const lit=clauses[j][k],neg=Number(lit<0),src=5*m+Math.abs(lit)-1,dst=i+k+1,lane=3*j+k+1;
   const A=bitpath(0,lane).map(y=>base(y,src)),C=bitpath(src,dst).map(y=>base(lane,R+y)),E=bitpath(lane,0).map(y=>base(y,dst));
   const t=path(A)+path(C)+path(E);edge(base(lane,src),base(lane,R+src));
   const upper=base(lane,R+dst),lower=base(lane,dst);
   const D=((t+2)&1)===neg?[upper,lower]:[upper,base(lane,R/2+dst),lower];
   path(D);
   const w=[...A,...C,...D.slice(1),...E.slice(1)];
   if(new Set(w).size!==w.length||(w.length-1)%2!==neg)throw Error("wire");
   wires.push({src,dst,w});
  }
 }
 return {pin,R,B,n:(3*m+1)*B,wires};
}
function wireTests(){
 let seed=117;const rng=n=>{seed=(Math.imul(1664525,seed)+1013904223)>>>0;return (seed>>>8)%n;};
 let tests=0,pins=0,sat=0;
 for(let k=0;k<200;k++){
  const v=1+rng(5),m=1+rng(7);
  const C=Array.from({length:m},()=>Array.from({length:3},()=> (1+rng(v))*(rng(2)?1:-1)));
  const f=encode(C,v);pins+=f.pin.length;
  for(let a=0;a<1<<v;a++){
   const row=Array(f.n).fill(-1);
   for(let j=0;j<m;j++){row[5*j]=2;row[5*j+4]=0;}
   for(const {src,w} of f.wires){const e=(a>>(src-5*m))&1;
    w.forEach((idx,j)=>{const b=e^(j&1);if(row[idx]!==-1&&row[idx]!==b)throw Error("crossed wire");row[idx]=b;});
   }
   const z=row.map(x=>Math.max(0,x)),truth=C.every(c=>c.some(l=>(((a>>(Math.abs(l)-1))&1)^Number(l<0))===1));
   let passed=true;
   for(const [i,t,b] of f.pin){
    let h;
    if(t===0)h=z[i];else if(b===1)h=(z[i]^z[i+t])&1; // depth-power-of-two odd read
    else {let w=z.slice(i,i+5);while(w.length>1)w=w.slice(1).map((x,j)=>Math.abs(x-w[j]));h=w[0];}
    if(h!==b)passed=false;
   }
   if(passed!==truth)throw Error("formula mismatch");
   tests++;sat+=Number(truth);
  }
 }
 return {tests,pins,sat};
}
console.log(JSON.stringify(wireTests(),null,2));
