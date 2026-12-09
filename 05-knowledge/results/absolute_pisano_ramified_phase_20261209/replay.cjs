"use strict";
const ck=(x,m)=>{if(!x)throw Error(m);};
const eq=(a,b,m)=>ck(JSON.stringify(a)===JSON.stringify(b),m+": "+JSON.stringify([a,b]));
const mod=(x,n)=>(x%n+n)%n;
const add=([a,b],[c,d])=>[a+c,b+d];
const mul=([a,b],[c,d],D=1)=>[a*c+D*b*d,a*d+b*c+b*d];
const pw=(k,n,D=1,shift=0)=>{
 let x=[1,0], a=[shift,1];
 for(;k;k=Math.floor(k/2),a=mul(a,a,D).map(z=>mod(z,n)))
   if(k%2)x=mul(x,a,D).map(z=>mod(z,n));
 return x;
};
const cyc=(p,k,a,D=1,shift=0)=>{
 const n=p**a, z=add(pw(k,n,D,shift),[-1,0]);
 let F=0; const images=new Set(), b=p**Math.max(a-1,0);
 for(let x=0;x<n;x++)for(let y=0;y<n;y++)
  if(mul(z,[x,y],D).every(t=>mod(t,n)===0)){ F++; images.add(mod(x,b)+","+mod(y,b)); }
 return [F,images.size];
};
const val=(m,p)=>{let s=0;while(m%p===0){s++;m/=p;}return s;};
for(const [p,D,shift,max] of [[5,1,0,3],[13,3,1,2],[29,7,2,1]]) {
 for(let a=1;a<=max;a++)for(let k of [1,4,8,16,4*p,8*p,12*p,4*p*p]) {
   const s=k%4?0:1+2*val(k/4,p);
   eq(cyc(p,k,a,D,shift),[p**Math.min(2*a,s),p**Math.max(0,Math.min(2*a-2,s-2))],"exact valuation fixed mass");
 }
}
const I=[[1,0],[0,1]], M=[[0,1],[1,1]], S=[[1,1],[0,-1]], P=[[0,1],[0,0]], B=[[0,1],[1,1]];
const tr=A=>[[A[0][0],A[1][0]],[A[0][1],A[1][1]]];
const mm=(A,B)=>A.map(row=>tr(B).map(c=>row[0]*c[0]+row[1]*c[1]));
const v=A=>A.flat();
let A=[I,M,S,mm(M,S)].map(v);
const det=A=>A.length===1?A[0][0]:A[0].reduce((s,x,j)=>s+(-1)**j*x*det(A.slice(1).map(r=>r.filter((_,i)=>i!==j))),0);
eq(Math.abs(det(A)),5,"crossed product lattice");
eq(Math.abs(det([I,M,P,mm(M,P)].map(v))),1,"divided difference saturation");
eq(mm(tr(P),B),mm(B,P),"self-adjoint for codifferent pairing");
eq(det(B),-1,"indefinite but perfect");
const Mi=[[-1,1],[1,0]], BP=mm(B,M), BM=mm(B,Mi), G=mm(Mi,S);
eq([det(BP),det(BM)],[1,1],"individually positive perfect charts");
ck(BP[0][0]>0&&BM[0][0]>0,"positive charts");
eq(mm(mm(tr(S),BP),S),BM,"conjugation swaps the positive charts");
eq(mm(mm(tr(G),BP),G),BP,"polarized comparison");
eq(mm(G,G),[[-1,0],[0,-1]],"central twist");
eq(det(BP.map((row,i)=>row.map((a,j)=>a+BM[i][j]))),5,"invariant trace pairing pays discriminant");
const J=[[0,-1],[1,0]], kron=(A,B)=>A.flatMap(a=>B.map(b=>a.flatMap(x=>b.map(y=>x*y))));
eq(mm(mm(tr(J),I),J),I,"auxiliary integral quarter-turn");
eq(kron(mm(G,G),mm(J,J)),kron(I,I),"square repaired by tensor mark");
for(const G of [I,M,S,mm(M,S)]) {
 const [x,y]=G.map(r=>2*r[0]+r[1]);
 eq(mod(x-2*y,5),0,"preserved ramification ideal");
}
const vv=[1,0,-1,1], ww=[1,-1,1,0];
const move=([a,b,d,e])=>[...G.map(row=>-row[0]*d-row[1]*e),...G.map(row=>row[0]*a+row[1]*b)];
const phiV=([a,b,d,e])=>[b,a+b,e,d+e];
const legs=[vv,phiV(vv),ww,phiV(ww)];
eq(Math.abs(det(legs)),5,"orthogonal Artin lines have index five");
for(const x of [vv,ww])eq(move(x),x,"fixed Artin frame");
for(const x of [vv,ww])eq(move(phiV(x)),x.map((a,i)=>a-phiV(x)[i]),"conjugation on coefficients");
const seam=([a,b,d,e])=>mod(d+3*e-2*(a+3*b),5);
for(const x of legs)eq(seam(x),0,"lines vanish at the seam");
for(const x of kron(I,I))eq(seam(move(x)),mod(-seam(x),5),"sign action at the seam");
const coeff=(p,a=2)=>{let n=p**a, out=0;
 // delta^2=p and Frobenius kills delta in the first quotient.
 for(let x=0;x<n;x+=p)for(let y=0;y<n;y+=p)
  if(mod(x*x+p*y*y-p,n)===0 && mod(2*x*y,n)===0)out++;
 return out;
};
for(const p of [2,3,5,13])eq(coeff(p),0,"no Frobenius lift mod p^2");
function gcd(a,b){return b?gcd(b,a%b):a;}
const period=n=>{let [a,b]=[0,1],k=0;do{[a,b]=[b,(a+b)%n];k++;}while(a!==0||b!==1);return k;};
const ws=Array.from({length:30},(_,i)=>i).filter(i=>gcd(i,30)===1);
const p8=period(3);
eq([period(5),period(25),period(11),period(41),period(11275)],[20,100,10,40,200],"periods of the tagged test");
eq(cyc(5,40,1),[25,1],"coarse fixed");
eq(cyc(5,40,2),[125,5],"fine fixed and coarse liftable");
eq(cyc(5,4,2),[5,1],"first partial period");
eq([ws.length,p8], [8,8],"candidate rank phase has one wheel lap");
const s=j=>mod(3*j,8), r=j=>7-j;
const lap=[], sr=j=>s(r(j));
for(let j=0;lap.length<8;j=sr(j))lap.push(j);
eq(lap,[0,5,6,3,4,1,2,7],"Frobenius/mirror mixed lap");
for(let j=0;j<8;j++)eq(sr(sr(j)),mod(j-2,8),"two swaps retain a phase translation");
function wheelNum(weights,den){
 let J=0n;
 for(let m=0;m<256;m++){
   let w=1n;const ix=[];
   for(let i=0;i<8;i++)if(m>>i&1){w*=BigInt(weights[i]);ix.push(i);}else w*=BigInt(den-weights[i]);
   for(let i=0;i<ix.length;i++){
     const a=ws[ix[i]]%10,b=ws[ix[(i+1)%ix.length]]%10;
     J+=w*BigInt(a===3&&b===7?1:a===7&&b===3?-1:0);
   }
 }
 return J;
}
ck(wheelNum(Array(8).fill(100),1000)>0n && wheelNum([101,101,99,99,99,99,101,101],1000)<0n,"phase-sensitive edge");
const z=add(pw(40,25),[-1,0]).map(x=>mod(x,25)/5);
eq([z,z[0]-2*z[1]].map((x,i)=>i===1?mod(x,5):x),[[2,1],0],"first-carry mod 5");
console.log("PASS: ramified periods, fixed and liftable points, crossed-product index and divided difference, no ring lift, and wheel lap.");
