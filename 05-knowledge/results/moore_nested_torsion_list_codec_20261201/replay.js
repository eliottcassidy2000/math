// Exact finite controls for the nested Moore list codec.
const assert=(c,m="assertion")=>{if(!c)throw Error(m)};
const mod=(n,p)=>(n%p+p)%p;
function mul(a,b){let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&16)a^=19;}return z}
function pow(a,e){let z=1;while(e){if(e&1)z=mul(z,a);a=mul(a,a);e>>=1;}return z}
const z=pow(2,3);assert(pow(z,5)===1&&z!==1);
const q=(x,y)=>{const v=mul(x,pow(y,4))^mul(pow(x,4),y);return v^mul(v,v);};
const star=i=>pow(z,mod(i,5));
const tbl=[["C5","C3","1","C9","C7"],["D4","C2","C4","C6","C8"],["D6","D2","C10","C12","D8"]];
const duads=[];
for(let i=0;i<5;i++){
 for(const [lane,a,b] of [[0,5,i],[1,mod(i-2,5),mod(i+2,5)],[2,mod(i-1,5),mod(i+1,5)]]){
  const val=(a===5?0:star(a))^star(b);
  assert(pow(mul(val,pow(star(i),14)),4)===mul(val,pow(star(i),14)));
  const cross=([1,4,5].includes(a)!==[1,4,5].includes(b));
  if(lane>0)assert(cross===!tbl[lane][i].startsWith("D"));
  duads.push({i,lane,a,b,val,T:tbl[lane][i]});
 }
}
assert(new Set(duads.map(x=>x.val)).size===15&&new Set(duads.map(x=>x.T)).size===15);
for(const x of duads)for(const y of duads){
 const m=[x.a,x.b].filter(a=>[y.a,y.b].includes(a)).length;
 assert(q(x.val,y.val)===(m%2));
 if(x.i===y.i&&x.lane!==y.lane)assert(m===0);
 if(x.i!==y.i)assert(m<2);
}
console.log("15 torsion placeholders: three pentads, five isotropic round-robin columns");
function allowedThirdParity(g){
 return g[0]+g[1]===1 && g[2]+g[3]===1 && g[0]+g[2]===1&&g[1]+g[3]===1;
}
const legal=[];
for(let mask=0;mask<16;mask++){const g=Array.from({length:4},(_,i)=>mask>>i&1);if(allowedThirdParity(g))legal.push(mask);}
assert(legal.join()==="6,9");
const rows=[];
for(let a=0;a<50;a++)for(let b=0;b<50;b++)rows.push([a,b,2*((a/2|0)+(b/2|0))%50+((a^b)&1)]);
for(let a=0;a<3;a++)for(let b=a+1;b<3;b++)assert(new Set(rows.map(r=>50*r[a]+r[b])).size===2500);
console.log("product OA control: 3 independent binary-coarse columns, exactly XOR/XNOR choices for third bit");

// Hoffman–Singleton control: choose one pentagon from five on its point shore.
// The middle is the other shore. The five coordinates give the whole internal
// adjacency without storing a single row of it. Compute at exact scale 25.
const phi=(x,i)=>mod(x%5-i*(x/5|0),5);
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)assert(new Set(Array.from({length:25},(_,x)=>5*phi(x,i)+phi(x,j))).size===25);
for(let x=0;x<25;x++)for(let y=0;y<25;y++){
 let same=0,closed=0;
 for(let i=0;i<5;i++){const d=mod(phi(x,i)-phi(y,i),5);if(d===0)same++;if([0,1,4].includes(d))closed++;}
 const projected=5*same-4;
 const known=17-5*closed;
 const out=2*(25*Number(x===y)-projected)+known;
 const native=(x/5|0)===(y/5|0)&&[2,3].includes(mod(x-y,5));
 assert(out===25*Number(native));
}
const profile=d=>{
 const m=d*d+1,r=d*(d-1),k=2*d+1;
 return [m,r,k,r*r,d*r*(r-2)/k];
};
assert(profile(2).join()==="5,2,5,4,0");
assert(profile(7).join()==="50,42,15,1764,784");
assert(784*42===32928);
for(let d=2;d<=3000;d++){const r=d*(d-1);
 assert((d*(r%(2*d+1))*((r-2)%(2*d+1)))%(2*d+1) === (15*powmodInverse32(2*d+1))%(2*d+1));
}
function powmodInverse32(n){let i=1;while((32*i)%n!==1)i++;return i;}
const [total,degree,cyc]=[250,57,30];
const weight=(total*degree-2*cyc)/2, pairs=((total-cyc)*6+cyc*4)/2;
assert(weight===7095&&pairs===720&&weight-(total-1)===6846);
assert(weight-pairs===6375&&weight-pairs+(3*(total-cyc)+cyc)/2===6720);
console.log("Hoffman–Singleton reconstructs exactly; degree-57 conditional pivots:",profile(7)[4],"; voltage list",weight-249);
