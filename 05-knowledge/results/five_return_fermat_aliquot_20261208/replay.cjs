function C(w){let c=0,a=1,h=1;for(let b of w){if(b==="1"){c=3*c+h;a*=3;}h*=2;}return [h-a,c];}
const old="00010011101";
function census111(){let z=[],none=0,phi={},p={};for(let i=0;i<1<<11;i++){let w=i.toString(2).padStart(11,"0");if(w.split("1").length!==6)continue;let [d,c]=C(w);let g=(c%5===0?5:1)*(c%361===0?361:c%19===0?19:1);phi[g]=(phi[g]||0)+1;
 if(c%1805===0){let a=[...w].reduce((a,x,j)=>a+(x!==old[j]),0);z.push({w,c,a});}if(c%361===0)p[w]=c;}
return {z,p,phi};}
function prof(rows){let n=rows.length,F=(1<<n)-1,E=new Int32Array((F+1)*n),S=new Int32Array(E.length),H=new Int32Array(F+1),R=new Int32Array(n),D=new Int32Array(n*n);H[0]=1;
for(let a=1;a<=F;a++)for(let x=a;x;x&=x-1){let z=x&-x,i=31-Math.clz32(z),b=a^z,e=0,s=0;if(!b){e=s=1;}else for(let y=b;y;y&=y-1){let w=y&-y,j=31-Math.clz32(w);if(rows[i]&w)s+=S[b*n+j];else e+=E[b*n+j];}E[a*n+i]=e;S[a*n+i]=s;H[a]+=e;}
for(let a=1;a<=F;a++){let b=F^a;for(let x=a;x;x&=x-1){let i=31-Math.clz32(x&-x);R[i]+=S[a*n+i]*H[b];if(E[a*n+i])for(let y=b;y;y&=y-1){let j=31-Math.clz32(y&-y);D[i*n+j]+=E[a*n+i]*S[b*n+j];}}}return [H[F],R,D];}
function profile(H,R,D,m){let n=R.length,A=H,B=0;for(let x=m;x;x&=x-1){let i=31-Math.clz32(x&-x);B+=R[i];for(let y=m;y;y&=y-1){let j=31-Math.clz32(y&-y);A-=D[i*n+j];}}return [A,B];}
function expand(rows,m,k){let n=rows.length,z=n+k;return [...rows.map((r,i)=>r+(((1<<(k+1))-1)<<n)-((m>>i&1)<<z)),...Array.from({length:k},(_,i)=>((1<<(z+1))-1)^((1<<(n+i+1))-1)),m];}
let q=241215975n;
function eg(a,b){if(!b)return[a,1n,0n];let [d,x,y]=eg(b,a%b);return[d,y,x-a/b*y];}
const mod=(a,m)=>(a%m+m)%m;
let x=mod(1064n*eg(361n,q)[1],q),d=q/25n,g=5n*d*mod(eg(d,5n)[1],5n);
console.log(Array.from({length:5},(_,i)=>[String((x+BigInt(i)*g)%q),String(2n**(1n<<BigInt(i))+1n)]));
let F=(j)=>old.slice(j)+old.slice(0,j);
const hist=census111();if(JSON.stringify(hist.phi)!=='{"1":374,"5":55,"19":22,"95":11}'||Object.keys(hist.p).length)throw Error("hist");
let a=[];for(let k=1;k<=22;k++)for(let s=0;s<=k;s++)if((2n**BigInt(k)-3n**BigInt(s))%361n===0n)a.push([k,s]);console.log(a,C(old+F(4)));
const t=Array.from({length:2048},(_,i)=>i.toString(2).padStart(11,'0')).filter(w=>w.split('1').length===6).map(w=>[w,C(w)[1]]);
let edges=0;for(let i=0;i<t.length;i++)for(let j=i+1;j<t.length;j++)if((t[i][1]+t[j][1])%1805===0)edges++;if(edges!==24)throw Error("edges");
console.log(edges,{"49":[58,124,25,112,32,4,53],"105":[28,65,66,38,110,7,41],"217":[4,145,242,183,33,67,155,49],"441":[114,20,105,211,132,154,50,71],"889":[292,61,288,325,493,328,263,111,130]});
for(let [h,r] of Object.entries({"49":[58,124,25,112,32,4,53],"105":[28,65,66,38,110,7,41],"217":[4,145,242,183,33,67,155,49],"441":[114,20,105,211,132,154,50,71],"889":[292,61,288,325,493,328,263,111,130]}))if(prof(r)[0]!==+h)throw Error("witness");