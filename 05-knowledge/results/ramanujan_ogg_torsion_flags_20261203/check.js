// Run with Node.js, no dependencies.
const ck=(x,name)=>{if(!x)throw Error(name)};
const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const mod=(x,p)=>(x%p+p)%p;
function ss(p){
  const chi=Array(p).fill(-1),inv=Array(p); chi[0]=0; inv[1]=1;
  for(let i=1;i<p;i++)chi[mod(i*i,p)]=1;
  for(let i=2;i<p;i++)inv[i]=mod(-Math.floor(p/i)*inv[p%i],p);
  const z=1728%p,r=[];
  for(let j=0;j<p;j++){
    const k=mod(j*(inv[mod(z-j,p)]??0),p);
    const [a,b]=j===0?[0,1]:j===z?[1,0]:[3*k%p,2*k%p];
    let trace=0; for(let x=0;x<p;x++)trace-=chi[mod(x*x*x+a*x+b,p)];
    if(!trace)r.push(j);
  }
  return r;
}
ck(eq(ss(29),[0,2,25]),"p29 j");
ck(eq(ss(163),[98,127]),"p163 j");
ck(ss(1103).length===23,"p1103 j");
ck(Array.from({length:32},(_,i)=>i+2).every(d=>1103%d!==0),"1103 prime");
const p=29,m=x=>mod(x,p);
const A=(x,y)=>[m(x[0]+y[0]),m(x[1]+y[1])];
const M=(x,y)=>[m(x[0]*y[0]+2*x[1]*y[1]),m(x[0]*y[1]+x[1]*y[0])];
const inv=x=>{let t=1;for(let i=0;i<27;i++)t=m(t*x);return t};
const I=x=>M([inv(m(x[0]**2-2*x[1]**2)),0],[x[0],-x[1]]);
const W=x=>M([4096,0],I(x));
const J=x=>{let y=A(x,[256,0]);return M(M(M(y,y),y),I(M(x,x)))};
const fibres=[[],[],[]], ts=new Set();
for(let a=0;a<p;a++)for(let b=0;b<p;b++){
  if(!a&&!b)continue;
  const x=[a,b], [j,k]=J(x), i=[0,2,25].indexOf(j);
  if(k||i<0)continue;
  fibres[i].push(x); ts.add(A(x,W(x)).join(","));
}
ck(eq(fibres,[[[5,0]],[[2,11],[2,18],[13,0]],[[6,0],[17,8],[17,21]]]),"X0(2) flag fibres");
ck(eq(W([2,11]),[17,8]) && eq(W([2,18]),[17,21]) && eq(W([5,0]),[13,0]) && eq(W([6,0]),[6,0]),"Fricke permutation");
ck(eq([...ts].sort(),["12,0","18,0","19,10","19,19"]),"Fricke quotient");
const ogg=[5,7,11,13,17,19,23,29,31,41,47,59,71], small=[11,29,31,71];
const rows=[[1,0],[2,1],[3,0],[4,1],[5,0],[6,1],[7,0],[8,1],[9,0],[10,1],[12,1],[4,2],[8,2],[12,2],[16,2]];
const sig=(d,ps)=>ps.map(p=>+((p+1)%d===0)).join("");
ck(new Set(rows.map(([d])=>sig(d,ogg))).size===9,"full patterns");
ck(new Set(rows.map(([d])=>sig(d,small))).size===9,"four primes");
ck(new Set(rows.map(([d,r])=>sig(d,small)+String(r===1))).size===15,"five-bit fingerprints");
const V=[0,1,2,3,4];
const P=a=>a.length?a.flatMap((v,i)=>P(a.filter((_,j)=>i!==j)).map(b=>[v,...b])):[[]];
const perms=P(V), edges=V.flatMap(i=>V.filter(j=>i<j).map(j=>[i,j])), free=edges.filter(([i,j])=>j>i+1);
const classes=new Map();
for(let mask=0;mask<64;mask++){
  const S=V.map(i=>V.map(j=>Math.sign(j-i)));
  free.forEach(([i,j],k)=>{if(mask>>k&1){S[i][j]=-1;S[j][i]=1}});
  const key=perms.map(p=>edges.map(([i,j])=>+(S[p[i]][p[j]]>0)).join("")).sort()[0];
  if(!classes.has(key)){
    const H=perms.filter(p=>p.slice(1).every((v,i)=>S[p[i]][v]>0)).length;
    const abs=V.map(i=>{const [a,b,c,d]=V.filter(x=>x!==i);return Math.abs(S[a][b]*S[c][d]-S[a][c]*S[b][d]+S[a][d]*S[b][c])}).sort();
    classes.set(key,{mask,H,abs,members:0,blue:0});
  }
  const c=classes.get(key);c.members++;
  if(free.every(([i,j])=>S[i][j]===S[4-j][4-i]))c.blue++;
}
ck(classes.size===12,"tournament classes");
const nine=[...classes.values()].filter(x=>x.members===9);
ck(eq(nine.map(({H,abs,blue})=>[H,abs,blue]),[[9,[1,1,1,1,1],1],[9,[1,1,1,3,3],3]]),"two nines");
ck(99n**2n+1n===58n*13n**2n && 9801n**2n-29n*1820n**2n===1n,"Pell");
ck(640320n**3n+1728n===163n*(2n**3n*3n**3n*7n*11n*19n*127n)**2n,"j minus 1728");
ck(640320n===2n**6n*3n*5n*23n*29n && 26390n===2n*5n*7n*13n*29n,"factorizations");
console.log("CM, Frobenius, four Ogg probes, and both five-site nine-tiling nodes: PASS");
