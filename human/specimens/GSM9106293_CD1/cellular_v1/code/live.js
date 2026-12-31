function distance(a,p){
 if(inside(a,p))return 0;
 let best=Infinity;
 for(let j=0;j<p.length;j++){
 let b=p[j],e=p[(j+1)%p.length],x=e[0]-b[0],y=e[1]-b[1],u=a[0]-b[0],v=a[1]-b[1],t=Math.max(0,Math.min(1,(x*u+y*v)/(x*x+y*y||1)));
 best=Math.min(best,(u-x*t)**2+(v-y*t)**2)}
 return Math.sqrt(best)
}
function territory(){
 const q=S(),p=q.p,r=R(),rad=3/D.um;
 const xs=p.map(v=>v[0]),ys=p.map(v=>v[1]),x0=Math.min(...xs)-rad,y0=Math.min(...ys)-rad,x1=Math.max(...xs)+rad,y1=Math.max(...ys)+rad;
 const others=L().concat(r.context).filter(t=>t!==q&&t.status!=='Reject'&&![0,1].some(h=>t.p.every(v=>v[h]<(h?y0:x0)-rad)||t.p.every(v=>v[h]>(h?y1:x1)+rad)));
 function owner(x,y){
 if(q.status==='Reject'||x<x0||x>x1||y<y0||y>y1)return -1;
 const a=[x,y],d=distance(a,p);
 if(d>rad||!inside(a,r.poly)||others.some(t=>distance(a,t.p)<=d+1e-10))return -1;
 return d===0?0:1
 }
 const sums=[0,0],genes={};
 for(let [x,y,j,n] of D.dots){if(j>=7)continue;let h=owner(x+r.dx/D.um,y+r.dy/D.um);if(h>=0){sums[h]+=n;let g=D.genes[j];genes[g]=(genes[g]||0)+n}}
 return {owner,x0,x1,y0,y1,sums,genes}
}
function region(c,t){
 let {x0,y0,x1,y1,owner}=t,step=Math.max(.14,(x1-x0)/150,(y1-y0)/150),nx=Math.ceil((x1-x0)/step),ny=Math.ceil((y1-y0)/step);
 let a=new Uint8Array((nx+2)*(ny+2)),w=nx+2;
 for(let j=1;j<=ny;j++)for(let l=1;l<=nx;l++)a[j*w+l]=owner(x0+(l-.5)*step,y0+(j-.5)*step)+1;
 c.beginPath();c.fillStyle='rgba(38,243,244,.23)';
 function seg(x,y,u,v){c.moveTo(...pt([x,y]));c.lineTo(...pt([u,v]))}
 for(let j=1;j<=ny;j++)for(let l=1;l<=nx;l++){
 let b=j*w+l;if(!a[b])continue;let x=x0+(l-1)*step,y=y0+(j-1)*step;
 if(a[b]===2)c.fillRect(...pt([x,y]),step*z+.2,step*z+.2);
 if(!a[b-1])seg(x,y,x,y+step);if(!a[b+1])seg(x+step,y,x+step,y+step);
 if(!a[b-w])seg(x,y,x+step,y);if(!a[b+w])seg(x,y+step,x+step,y+step)}
 c.strokeStyle='black';c.lineWidth=4;c.stroke();c.strokeStyle='#8fffff';c.lineWidth=2;c.stroke()
}
