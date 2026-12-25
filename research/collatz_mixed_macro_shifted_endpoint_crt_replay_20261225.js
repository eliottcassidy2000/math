// Exact replay of the interior CRT + greedy suffix sieve.
// Run with node; optional first/last cone rungs as decimal arguments.
const S=10n**100n,delta=BigInt(process.argv[4]??0);
function I(c){let a=0n;for(let i=0n;i<260n;i++){let m=2n*i+1n;a+=2n*S/(m*c**m)}return[a,a+261n]}
const [l2,u2]=I(3n),[l3,u3]=I(2n),U=[49373105075258054570781n,31150961018190238869556n],V=[2727782575569043909543559n,1721039188200292347893905n],X=2n**86n;
const P8=[],P9=[],P3=[],P4=[],inv=[];const depth=29,D=16;
for(let j=0;j<=depth;j++){P8[j]=8n**BigInt(j);P9[j]=9n**BigInt(j);P3[j]=3n**BigInt(j);P4[j]=4n**BigInt(j)}
function egcd(a,b){let x=1n,y=0n;while(b){let q=a/b;[a,b]=[b,a%b];[x,y]=[y,x-q*y]}return x}
for(let d=0;d<=depth;d++){inv[d]=[];for(let r=0;r<=D;r++)inv[d][r]=(egcd(P8[d],P3[r])%P3[r]+P3[r])%P3[r]}
function W(x){let w=0n,weight=1n;for(let i=0;i<D;i++){if(x%3n===1n){x=(4n*x-1n)/3n;weight*=3n}else{x*=2n;w+=2n*weight*P4[D-i-1];weight*=2n}}return w}
function run(z){
let a=z+1n,b=2n*z+1n,L=a*U[0]+b*V[0],K=a*U[1]+b*V[1],g=L*l2-K*u3,G=L*u2-K*l3;
let cap=(8n-delta)*(S+g)/g-7n,lo=(X+6n)/2n,hi=(cap+5n)/2n,limit=[],scale=[],coeff=[],consts=[];
for(let d=0;d<=depth;d++){let den=4n*P9[d]*S*(S+g);scale[d]=den;coeff[d]=g*4n*P9[d]*S;consts[d]=(S-G)*(S+g);limit[d]=((8n-delta)*den-(X+7n)*coeff[d])/consts[d]}
let visits=0,leaves=0,pruned=0,crtPrune=0,sole=0,examples=[],mx=0;
function walk(h,y,d,N){
 visits++;if(N>limit[d]){pruned++;return}if(h>hi)return;
 let q=h>=lo?0n:(lo-h+P8[d]-1n)/P8[d],m=h+q*P8[d];
 if(m>hi)return;
 let E=(8n-delta)*scale[d]-(2n*m+2n)*coeff[d]-N*consts[d];
 if(E<0n){pruned++;return}
 let r=0;
 if(d>=12){
 while(r<D && 2n*E*P4[r]<scale[d]*P3[r])r++;
 if(r>0){
  let t=(((6n-delta)*((P3[r]+1n)/2n)-h)*inv[d][r]%P3[r]+P3[r])%P3[r];
  let h0=h+P8[d]*t,mod=P8[d]*P3[r];
  let mm=h0>=m?h0:h0+(m-h0+mod-1n)/mod*mod;
  if(mm>hi){crtPrune++;return}
  m=mm;E=(8n-delta)*scale[d]-(2n*m+2n)*coeff[d]-N*consts[d];
  if(E<0n){crtPrune++;return}
  let rr=r;while(rr<D&&2n*E*P4[rr]<scale[d]*P3[rr])rr++;
  while(rr>r){r=rr;t=(((6n-delta)*((P3[r]+1n)/2n)-h)*inv[d][r]%P3[r]+P3[r])%P3[r];h0=h+P8[d]*t;mod=P8[d]*P3[r];mm=h0>=m?h0:h0+(m-h0+mod-1n)/mod*mod;if(mm>hi){crtPrune++;return}m=mm;E=(8n-delta)*scale[d]-(2n*m+2n)*coeff[d]-N*consts[d];if(E<0n){crtPrune++;return}while(rr<D&&2n*E*P4[rr]<scale[d]*P3[rr])rr++}
  if(m+mod>hi){sole++;let x=2n*m-5n,w=W(x+delta),dd=d,NN=N,yy=y+P9[d]*((m-h)/P8[d]);while(dd<depth){let residue=yy%8n;if(residue!==0n&&residue!==7n)return;let s=residue===7n?1n:0n;yy=(9n*yy+s)/8n;dd++;NN=9n*NN+(s===0n?P8[dd]:0n);let B=(8n-delta)*scale[dd]-(2n*m+2n)*coeff[dd]-NN*consts[dd];if(B<0n||w*scale[dd]>B*P4[D])return}
  let B=(8n-delta)*scale[depth]-(2n*m+2n)*coeff[depth]-NN*consts[depth];if(w*scale[depth]>B*P4[D])return;leaves++;let j=depth;while(yy%8n===0n||yy%8n===7n){let s=yy%8n===7n?1n:0n;yy=(9n*yy+s)/8n;j++}mx=Math.max(mx,j);if(examples.length<20)examples.push([String(x),j]);return}
 }
 }
 if(d===depth){let x=2n*m-5n;if(W(x+delta)*scale[d]>E*P4[D])return;leaves++;let yy=y+P9[d]*((m-h)/P8[d]),j=d;while(yy%8n===0n||yy%8n===7n){let s=yy%8n===7n?1n:0n;yy=(9n*yy+s)/8n;j++}mx=Math.max(mx,j);if(examples.length<20)examples.push([String(x),j]);return}
 for(let s=0n;s<=1n;s++){let t=((-(y+s))%8n+8n)%8n;walk(h+P8[d]*t,(9n*(y+P9[d]*t)+s)/8n,d+1,9n*N+(s===0n?P8[d+1]:0n))}
 }
 walk(0n,0n,0,0n);return {z:String(z),visits,leaves,pruned,crtPrune,sole,mx,examples};
}
const first=BigInt(process.argv[2]??27),last=BigInt(process.argv[3]??27);
for(let z=first;z<=last;z++)console.log(JSON.stringify({delta:String(delta),...run(z)}));
