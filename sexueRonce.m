clear all; close all;

%octave --gui

Kc=20;
cREC=[];vS=[];vN=[];vZS=[];vZN=[];IkREC1=[];IkREC2=[];lambdaREC=[];AREC=[];BREC=[];CREC=[];

fid = fopen('vRECh91.csv','wt');

#Iterations for different values of the climate change speed c
for kc=18:18
  m=150*1;
  n=2^10;
  tfinal=40;
  L=100*1;
  kplot=round(tfinal);
  lplot=20;
  rhoin=.6;
  A=2;%0.1053%2;%0.010050%0.1053;
  %A=10^(-2*(Kc-kc)/Kc)
  B=1.6971%1.6971%1.2%0.6041%0.6327;
  C=2-1%4.0201%0.5025-1;
  c=(kc)*2/Kc%c=0%c=(kc)*2/Kc%0.5/(sqrt(0.1));
  %c=1.1
  %sigma=30;

  %A=0.1, B=1, C=1,(c=1->speed 1.28), (c=1.25->speed 1.48), (c=1.5->speed 1.58),
  % c-> speed
  % (0 0.4 0.4) (0.25 -0.138 0.649) (0.5 0.158 0.88) (0.75 0.486 1.097) (1 1.037 1.298)
  % (1.25 1.265 1.48) (1.5 1.64 1.64) (1.75 1.78 1.76)
  % 1.85 ext


  K=L*B+40;
  eps=1;

  #Phase d'initialisation
  dx=L/(m); x=(1:m)*dx;
  dv=K/n; v=(1:n)*dv;
  dt=0.2*dx^2/2;
  nu=eps*dt/(dx*dx);

  #Inintialisation de la population
  nd=zeros(m,n);
  nd(floor(m/2),floor(n/2))=1;
  Zopt0=K/2+B*(x-L/2);
  Zopt=Zopt0;prop=0.4;
  for j=1:n
      for i=1:m
          nd(i,j)=exp(-10^(-1)*((abs(x(i)-L*prop))^2/80+(v(j)-Zopt(round(m*prop)))^2));%+(v(j)-Zopt(i))^2));
      end
  end
  nd0=nd;
  ndd=nd;
  Iplot=zeros(kplot,m);
  nplot=zeros(kplot,m,n);
  R=zeros(m,n);

  #Calculation of the reproduction kernel to compute the reproduction term as a double convoilution
  clear v2
  for i=1:n
      v2(i)=-v(n-i+1);
  end
  v2=[v2 0 v];
  Q=exp(-(v2).^2/8)/sqrt(2*pi);

  #Initialisation des indices et tableaux
  xshift=0;
  yshift=0;
  xt=[];xtm=[];Zt=[];Ztm=[];Ikrec=[];
  tx=[];speedrec=[];speedrecm=[];speedrecz=[];speedreczm=[];
  kpt=0;
  lpt=0;
  temps=0;

  #Boucle en temps
  while temps < tfinal

    Zopt=K/2+B*(x+xshift-L/2)-c*temps;
    temps;
    dt=min(dt, tfinal-temps);
    nd00=nd;
    # Calculation of the time step iteration
    for i=1:m
     iopt=round((Zopt(i)-v(1))/(v(n)-v(1))*n);
     im=max(round(iopt-(10+sqrt(2/A))/dv),1);ip=min(round(iopt+(10+sqrt(2/A))/dv),n);
     di=ip-im+1;
     Ik(i)=norm(nd(i,:),1)*dv;
     clear tric truc chose;
     # calculation of the birth term
     if Ik(i)>10^-5
      f=nd(i,im:ip);
      Qtemp=Q(floor(length(Q)/2-di)+1:ceil(length(Q)/2+di));
      tric=conv(conv(Qtemp,f)*dv,f)*dv;
      for j=1:di truc(j)=tric(2*j+di-1);end
      chose=[nd(i,1:im-1) (C+1)/Ik(i)*truc nd(i,ip+1:n)];
     else
      chose=zeros(1,n);
     end
     ndd(i,:)=nd(i,:)+dt*(chose-((C-A/2)+min(A/2*(v-yshift-Zopt(i)).^2,20)+Ik(i)).*nd(i,:));
    end
    #Boundary values
    nd(2:m-1,2:n-1)=ndd(2:m-1,2:n-1)+nu*(ndd(1:m-2,2:n-1)+ndd(3:m,2:n-1)-2*ndd(2:m-1,2:n-1));
    nd(m,2:n-1)=nd(m-1,2:n-1);
    for j=2:n-10
     alpha=dx*B/dv;
     deltaj=floor(alpha)+1;
     nd(1,j)=alpha/deltaj*nd(2,j+deltaj)+(deltaj-alpha)/deltaj*nd(2,j);
    end
    nd(1,n-10:n-1)=nd(2,n-10:n-1);
    nd(2:m-1,1)=0;
    nd(2:m-1,n)=0;
    nd(1,1)=.5*nd(2,1) +.5*nd(1,2);
    nd(1,n)=.5*nd(2,n) +.5*nd(1,n-1);
    nd(m,1)=0;
    nd(m,n)=.5*nd(m,n-1) +.5*nd(m-1,n);

    #Recording of the position of the population rightmost and leftmost)
    tx=[tx temps];Ikrec=[Ikrec norm(Ik,1)];

    #Calculation of the rightmost position occupied by the population
    k=m;thresholdI=0.03;
    while Ik(k)<thresholdI&&k>1
        k=k-1;
    end
    k=min(k, length(Ik)-1);
    thetaI=(thresholdI-Ik(k+1))/(Ik(k)-Ik(k+1));
    thetaI=min(1,thetaI);thetaI=max(0,thetaI);
    XtI=thetaI*k*dx+(1-thetaI)*(k+1)*dx+xshift;
    xt=[xt XtI];
    speed=(xt(length(tx))-xt(floor(length(tx)/2)+1))/(max(dt,tx(length(tx))-tx(floor(length(tx)/2)+1)));
    speedrec=[speedrec speed];
    zk=sum(nd(k,:).*v)/sum(nd(k,:));
    zk1=sum(nd(k+1,:).*v)/sum(nd(k+1,:));
    ZtI=thetaI*zk+(1-thetaI)*zk1-yshift;
    Zt=[Zt ZtI];
    speedz=(Zt(length(tx))-Zt(floor(length(tx)/2)+1))/(max(dt,tx(length(tx))-tx(floor(length(tx)/2)+1)));
    speedrecz=[speedrecz speedz];

    #Calculation of the leftmost position occupied by the population
    km=2;
    while Ik(km)<thresholdI&&km<m
        km=km+1;
    end
    thetaI=(thresholdI-Ik(km-1))/(Ik(km)-Ik(km-1));
    thetaI=max(0,thetaI);thetaI=min(1,thetaI);
    XtI=thetaI*km*dx+(1-thetaI)*(km-1)*dx+xshift;
    xtm=[xtm XtI];
    speedm=(xtm(length(tx))-xtm(floor(length(tx)/2)+1))/(max(dt,tx(length(tx))-tx(floor(length(tx)/2)+1)));
    speedrecm=[speedrecm speedm];
    zk=sum(nd(km,:).*v)/sum(nd(km,:));
    zk1=sum(nd(km-1,:).*v)/sum(nd(km-1,:));
    ZtIm=thetaI*zk+(1-thetaI)*zk1-yshift;
    Ztm=[Ztm ZtIm];
    speedzm=(Ztm(length(tx))-Ztm(floor(length(tx)/2)+1))/(max(dt,tx(length(tx))-tx(floor(length(tx)/2)+1)));
    speedreczm=[speedreczm speedzm];

    #Calculation populstion size evolution rate in log scale
    lambda=log(Ikrec(length(tx))/Ikrec(floor(length(tx)/2)+1))/(max(dt,tx(length(tx))-tx(floor(length(tx)/2)+1)));

    #After a sufficient number of step, the following instences are launched, to recenter the population and plot the results
    if (temps > tfinal*(kpt/kplot)|| temps>tfinal-2*dt)
      temps
      kpt=kpt+1;
      imin=m;imax=1;
      #Shift in x if the population approaches the large x limit of the calculation window
      Mx = sum(nd, 2);
      xcm=sum(x.*(Mx'))/sum(Mx);
      if xcm>0.6*x(length(x))
        nd1=nd;
        xshift=xshift+x(round(length(x)/5));
        k = round(length(x)/5);
        ndtemp=nd';
        ndtemp2 = [ndtemp(:,k+1:size(ndtemp,2)),zeros(size(ndtemp,1),k)];
        nd=ndtemp2';
        nd = [zeros(size(nd,1),k),nd(:,k+1:end)];
        tempsxshift=temps
        nd2=nd;
      end

      #Shift in y if the population approaches the large x limit of the calculation window
      My = sum(nd, 1);
      ycm=sum(v.*(My))/sum(My);
      if ycm<0.4*v(length(v))3
        nd3=nd;
        yshift=yshift+v(round(length(v)/5));
        k = round(length(v)/5);
        nd = [zeros(size(nd,1),k),nd(:,1:size(nd,2)-k)];
        %nd = [zeros(k, size(nd,2)); nd(1:end-k,:)];
        tempsyshift=temps
        nd4=nd;
      end

      #Calculation of the mean phenotypic trait
      for i=1:m
        if Ik(i)>0.001
          Zk(i)=norm(nd(i,1:n).*v,1)/norm(nd(i,1:n),1);
          imin=min(imin,i);imax=max(imax,i);
        else
          Zk(i)=0;
        end
      end
      #Graphical representations of the results
##          figure(1)
##          pcolor(x(10:m-10),v(10:n-10),nd(10:m-10,10:n-10)'),shading interp, drawnow;
##          figure(2)%plot(x,Zk,'b',x,Zopt,'r')
##          plot(x, Ik),title('N'), drawnow;
##          if imin<imax
##              figure(3)
##              plot(x(imin:imax),Zk(imin:imax),'r', x,Zopt,'k',x,Zopt0,'k--',x, Zopt-sqrt(2/A),'b',x, Zopt+sqrt(2/A)),title('Z'), drawnow;
##          end
##        figure(4)
##  	    plot(tx,xt,'k',tx,xtm,'r'),legend('northen tip','southern tip'),xlabel('t'),ylabel('x where I=0.5'),title(['Position of the front t->X(t), mean speed south=' num2str(speedm) 'north=' num2str(speed)]), drawnow;
##              figure(5)
##        semilogy(tx,Ikrec,'b',tx,exp(lambda*tx),'r' ),xlabel('t'),ylabel('total pop size')

      if temps > tfinal*(lpt/lplot)
        lpt=lpt+1;
      end
    end
    temps=temps+dt;
  end

  #Recording of the main sdata of the calculations
  cREC=[cREC c];vS=[vS speedm];vN=[vN speed];vZS=[vZS speedzm];vZN=[vZN speedz];
  IkREC1=[IkREC1 Ikrec(floor(length(Ikrec)*0.8)+1)];IkREC2=[IkREC2 Ikrec(length(Ikrec))];
  lambdaREC=[lambdaREC lambda];AREC=[AREC A];BREC=[BREC B];CREC=[CREC C];

end

%fid = fopen('vRECdifferentsA.csv','wt');
fprintf(fid,'c,vS,vN,vZS,vZN,Ik1,Ik2,lambda,A,B,C,tfinal\n');
for j=1:length(cREC)
  %fprintf(fid,'%d, %d, %d, %d, %d, %d, %d\n',[cREC(j)*sqrt(2/5) vS(j)*sqrt(2/5) vN(j)*sqrt(2/5) vZS(j)*sqrt(2/5)*sqrt(0.1) vZN(j)*sqrt(2/5)*sqrt(0.1) IkREC1(j) IkREC2(j)]');
  fprintf(fid,'%d, %d, %d, %d, %d, %d, %d,%d,%d,%d,%d,%d\n',[cREC(j) vS(j) vN(j) vZS(j) vZN(j) IkREC1(j) IkREC2(j) lambdaREC(j) AREC(j) BREC(j) CREC(j) tfinal]');
end
fclose(fid)










