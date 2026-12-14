const must=x=>{if(!x)throw Error("certificate")};
function gaps(turns){let out=[turns[0]];for(let i=1;i<turns.length;i++){let s=Math.sign(turns[i]-turns[i-1]);for(let x=turns[i-1]+s;x!==turns[i];x+=s)out.push(x);out.push(turns[i]);}return out;}
let checks=0;
for(let r=3;r<=14;r++)for(let a=2;a<=14;a++)for(let b=a+1;b<=30;b++){
 const turns=[1,...Array.from({length:r},(_,i)=>i%2?a:b)],g=gaps(turns),offset=[0];
 for(const x of g)offset.push(offset.at(-1)+2*x);
 const cent=[];let k=1;for(let i=1;i<=r;i++){
  k+=Math.abs(turns[i]-turns[i-1]);const q=turns[i],sign=i%2?1:-1;
  cent.push(4*offset[k]-sign*(2*q+sign)**2);
 }
 for(let i=0;i<r;i+=2)for(let j=1;j<r;j+=2){
   let h=(j-1-i)/2;
   must((cent[j]-cent[i])/2===4*(h+1)*b*b-4*h*a*a+1);checks++;
 }
 must(g.length-1===r*b-(r-1)*a-1);
}
for(let w=1;w<=300;w+=3)must(w*(w+1)+2*(2*w+3)===(w+2)*(w+3));
console.log({checks,terminalSkips:100});
