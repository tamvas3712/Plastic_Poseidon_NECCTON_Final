%close all;
clear all;
load coastMed.dat;
coast=coastMed;

%load microAllnew300yiannis.dat
%a=microAllnew300yiannis;
load microAllnew300yiannisNewMed10.dat
a=microAllnew300yiannisNewMed10;

%b1=load('MicroValida_2010_2012med10newFreeYiaNewMon.dat');
%b1=load('FreeContFrag/MicroValida_2010_2012med10newFreeContNoFrag.dat');
b1=load('Valida/MicroValida_2010_2012med10newFreeCont481Frag.dat');
b2=load('Valida/MicroValida_2010_2012med10newFreeCont471Frag.dat');
b3=load('Valida/MicroValida_2010_2012med10newFreeCont491Frag.dat');
b4=load('Valida/MicroValida_2010_2012med10newFreeCont501Frag.dat');

%b1=load('MicroValida_2010_2012med10newFreeContYiaNew10.dat');
%b1=load('MicroValida_2010_2012med10newFreeContNo3Frag.dat');
%b1=load('MicroValida_2010_2012med10newFreeYiaNew3.dat');
%b=load('Run2010_2017paper1/MicroPlastic_2010_2017size.dat');
%b1=load('MicroPlastic_2010_2017sizeYia.dat');
%b2=load('MicroPlastic_2010_2017sizeYia.dat');

%b=load('MicroPlastic_2010_2011size6.dat');
%b=load('MicroPlastic_claim_model144fdepNewPap2018_2019refTsize2y.dat');
im=431;
jm=156;
kmax=15;
xxleft=-7;
yybot=30.25;
xstep=0.1;ystep=0.1;
nvarall=2;
for i=1:im;
for j=1:jm;
aloni10(j,i)=xxleft+(i-1)*xstep;
alati10(j,i)=yybot+(j-1)*ystep;
end;
end;


%mon=a(:,2);
%vvar(1:length(mon),1)=999.;
%day=a(:,3);
%year=a(:,1);
%ttime=year+mon/12+day/365;


llon=a(:,1);k=find(llon>300.);llon(k)=llon(k)-360;clear k;
llat=a(:,2);

iseas=b1(:,1);

ivar=1;
str_var=['Microplastic<5mm'];
str_varmodel=['Microplastic<5mm'];

for i=1:length(a);
    %vvar(i,1)=a(i,4)/150000;
    vvar(i,1)=a(i,3)*1.e-6;

    %vvar_model(i,1)=b(i,2)/1000000;
    vvar_model1(i,1)=nansum(b1(i,2:5))/1*1.e-6;
    vvar_model2(i,1)=nansum(b2(i,2:5))/1*1.e-6;
    vvar_model3(i,1)=nansum(b3(i,2:5))/1*1.e-6;
    vvar_model4(i,1)=nansum(b4(i,2:5))/1*1.e-6;
%     totmicroAll(i)=nansum(b1(i,2:5))/1;
%     totmicro1(i)=b1(i,2)/1;
%     totmicro2(i)=b1(i,3)/1;
%     totmicro3(i)=b1(i,4)/1;
%     totmicro4(i)=b1(i,5)/1;
   
end
% totmicro1mean=nanmean(totmicro1)./nanmean(totmicroAll)
% totmicro2mean=nanmean(totmicro2)./nanmean(totmicroAll)
% totmicro3mean=nanmean(totmicro3)./nanmean(totmicroAll)
% totmicro4mean=nanmean(totmicro4)./nanmean(totmicroAll)

    k=find(vvar<=0.) ;vvar(k)=nan;clear k;
    k=find(vvar_model1<=0.) ;vvar_model1(k)=nan;clear k;
    k=find(vvar_model2<=0.) ;vvar_model2(k)=nan;clear k;
    k=find(vvar_model3<=0.) ;vvar_model3(k)=nan;clear k;
    k=find(vvar_model4<=0.) ;vvar_model4(k)=nan;clear k;
   
%    k=find(llon>=8.4 & llon<8.5 & llat>42.3 & llat<42.4 ) ;vvar_model(k)=nan;vvar(k)=nan;clear k;
%k=find(year<2018);vvar(k)=nan;clear k;

%k=find(iseas~=0);vvar(k)=nan;vvar_model(k)=nan;clear k;

% figure
% plot(coastMed(:,1),coastMed(:,2),'k');
% hold on;
% plot(llon,llat,'r+','markersize',6)
% title('Data Locations','fontsize',12);

%lon1=7.3;lon2=10.5;lat1=43.7;lat2=44.5;
%lon1=3.1084;lon2=5.8058;lat1=43.0792;lat2=43.5523;
lon1=-7;lon2=36;lat1=30;lat2=46;

clear k;
k=find(llon>lon1 & llon<lon2 & llat>lat1 &llat<lat2);

var=vvar(k,ivar);lon=llon(k);lat=llat(k);var_m1=vvar_model1(k,ivar);var_m2=vvar_model2(k,ivar);
var_m3=vvar_model3(k,ivar);
var_m4=vvar_model4(k,ivar);

clear kk
kk=find(var==0.);var(kk)=nan;var_m1(kk)=nan;var_m2(kk)=nan;var_m3(kk)=nan;var_m4(kk)=nan;

% str_m=['Model ' str_var(ivar,:) '/ 0-50m ' num2str(season(seas,:)),'/1990-1999']; 

map=colormap(jet)
varmin=min(var);ivarmin=floor(varmin);
%varmax=max(var);ivarmax=floor(varmax);
%varmax=800000;ivarmax=floor(varmax);
%varmax=200000;ivarmax=floor(varmax);
%varmax=1;ivarmax=floor(varmax);
%fact=1.e+5;
fact=1;
varmin=log(0.0005*fact);ivarmin=floor(varmin);
varmax=log(2*fact);ivarmax=floor(varmax);


varscale=(ivarmax-ivarmin)/(length(map)-1);
varsca=(ivarmax-ivarmin)/8;

yticklab(1,:)=[0.001 0.002 0.005 0.01 0.02 0.05 0.1 0.2 0.5 1. 2 5 20]*fact;
yticklabels={yticklab(1,:)};
ytickloc=log(yticklab(1,:));


%for i=1:8;
%varticks(i)=(ivarmin+(i-1)*varscale-ivarmin)/varscale+1;
%varticklab(i)={int2str((i)*10*2000)};
%end;

colormap(jet)

figure;
subplot(321)
ii=1;
for n=1:size(lon);
if( ~isnan(var_m1(n))  & ~isnan(var(n)) & ~isnan(var_m2(n)) & ~isnan(var_m3(n)) & ~isnan(var_m4(n)) );
    %if(~isnan(var(n)));
    var1(ii)=var(n);
    ii=ii+1;
colori=(log(var(n))-ivarmin)/varscale+1;
icol1=floor(colori);icol2=icol1+1;
if(icol1<1);icol1=1;end;if(icol2<1);icol2=1;end;
if(icol1>length(map));icol1=length(map);end;if(icol2>length(map));icol2=length(map);end;
colora=colori-icol1;
co=colora*map(icol2,:)+(1-colora)*map(icol1,:);
h=plot(lon(n),lat(n),'Color',co,'Marker','.','MarkerSize',20);
hold on;
end;
end;
pause(3);
hold on;
plot(coastMed(:,1),coastMed(:,2),'k');
hold on;
axis equal;axis tight;
%plot(lon(k,is,kz),lat(k,is,kz),'k+','MarkerSize',5)
set(gca,'XLim',[lon1 lon2],'YLim',[lat1 lat2]);
caxis([varmin varmax]);
colormap(jet)
%h1=colorbar('vertic');
%set(h1,'YTick',ytickloc,'YTickLabel',yticklabels)
%set(h1,'YTickLabel',varticklab)

%set(h1,'YTick',varticks,'YTickLabel',varticklab)
%colorbar('horiz')

str1=num2str(nanmean(var1),'%5.2f\n');
str2=num2str(nanmedian(var1),'%5.2f\n');
str3=num2str(nanstd(var1),'%5.2f\n');

str=['mean=',str1,', median=',str2,', std=',str3];
title('Microplastics 0.3-5mm (#/m2)','fontsize',12);
text(lon1+0.05,lat2-0.05,'Data');
text(lon2-0.5,lat2-0.05,str);

 colormap(jet)
 
 pause(3);
 
%figure;
subplot(323)

ii=1;
for n=1:size(lon);
   if( ~isnan(var_m1(n))  & ~isnan(var(n)) & ~isnan(var_m2(n)) & ~isnan(var_m3(n)) & ~isnan(var_m4(n)) );
          
    var2(ii)=var_m1(n);
    ii=ii+1;
colori=(log(var_m1(n))-ivarmin)/varscale+1
icol1=floor(colori);icol2=icol1+1;
if(icol1<1);icol1=1;end;if(icol2<1);icol2=1;end;
if(icol1>length(map));icol1=length(map);end;if(icol2>length(map));icol2=length(map);end;
colora=colori-icol1;
co=colora*map(icol2,:)+(1-colora)*map(icol1,:);
h=plot(lon(n),lat(n),'Color',co,'Marker','.','MarkerSize',20);
hold on;
end;
end;

pause(3);

hold on;
plot(coastMed(:,1),coastMed(:,2),'k');
hold on;
axis equal;axis tight;
%plot(lon(k,is,kz),lat(k,is,kz),'k+','MarkerSize',5)
set(gca,'XLim',[lon1 lon2],'YLim',[lat1 lat2]);
caxis([varmin varmax]);
colormap(jet)
%h1=colorbar('vertic');
%set(h1,'YTick',ytickloc,'YTickLabel',yticklabels)
h1=colorbar('horiz');
set(h1,'XTick',ytickloc,'XTickLabel',yticklabels)

%set(h1,'YTick',varticks,'YTickLabel',varticklab)
%colorbar('horiz')

str1=num2str(nanmean(var2),'%5.2f\n');
str2=num2str(nanmedian(var2),'%5.2f\n');
str3=num2str(nanstd(var2),'%5.2f\n');

 str=['mean=',str1,', median=',str2,', std=',str3];
text(lon1+0.05,lat2-0.05,'Med Model');
text(lon2-0.5,lat2-0.05,str);
 
 pause(3);
 
%figure;
subplot(324)

ii=1;
for n=1:size(lon);
  if( ~isnan(var_m1(n))  & ~isnan(var(n)) & ~isnan(var_m2(n)) & ~isnan(var_m3(n)) & ~isnan(var_m4(n)) );
    
    var3(ii)=var_m2(n);
    ii=ii+1;
colori=(log(var_m2(n))-ivarmin)/varscale+1
icol1=floor(colori);icol2=icol1+1;
if(icol1<1);icol1=1;end;if(icol2<1);icol2=1;end;
if(icol1>length(map));icol1=length(map);end;if(icol2>length(map));icol2=length(map);end;
colora=colori-icol1;
co=colora*map(icol2,:)+(1-colora)*map(icol1,:);
h=plot(lon(n),lat(n),'Color',co,'Marker','.','MarkerSize',20);
hold on;
end;
end;

pause(3);

hold on;
plot(coastMed(:,1),coastMed(:,2),'k');
hold on;
axis equal;axis tight;
%plot(lon(k,is,kz),lat(k,is,kz),'k+','MarkerSize',5)
set(gca,'XLim',[lon1 lon2],'YLim',[lat1 lat2]);
caxis([varmin varmax]);
colormap(jet)
%h1=colorbar('vertic');
%set(h1,'YTick',ytickloc,'YTickLabel',yticklabels)
h1=colorbar('horiz');
set(h1,'XTick',ytickloc,'XTickLabel',yticklabels)

%set(h1,'YTick',varticks,'YTickLabel',varticklab)
%colorbar('horiz')

str1=num2str(nanmean(var3),'%5.2f\n');
str2=num2str(nanmedian(var3),'%5.2f\n');
str3=num2str(nanstd(var3),'%5.2f\n');

 str=['mean=',str1,', median=',str2,', std=',str3];
text(lon1+0.05,lat2-0.05,'Med Model');
text(lon2-0.5,lat2-0.05,str);
 
pause(3);

%figure;
subplot(325)

ii=1;
for n=1:size(lon);
   if( ~isnan(var_m1(n))  & ~isnan(var(n)) & ~isnan(var_m2(n)) & ~isnan(var_m3(n)) & ~isnan(var_m4(n)) );
          
    var4(ii)=var_m3(n);
    ii=ii+1;
colori=(log(var_m3(n))-ivarmin)/varscale+1
icol1=floor(colori);icol2=icol1+1;
if(icol1<1);icol1=1;end;if(icol2<1);icol2=1;end;
if(icol1>length(map));icol1=length(map);end;if(icol2>length(map));icol2=length(map);end;
colora=colori-icol1;
co=colora*map(icol2,:)+(1-colora)*map(icol1,:);
h=plot(lon(n),lat(n),'Color',co,'Marker','.','MarkerSize',20);
hold on;
end;
end;

pause(3);

hold on;
plot(coastMed(:,1),coastMed(:,2),'k');
hold on;
axis equal;axis tight;
%plot(lon(k,is,kz),lat(k,is,kz),'k+','MarkerSize',5)
set(gca,'XLim',[lon1 lon2],'YLim',[lat1 lat2]);
caxis([varmin varmax]);
colormap(jet)
%h1=colorbar('vertic');
%set(h1,'YTick',ytickloc,'YTickLabel',yticklabels)
h1=colorbar('horiz');
set(h1,'XTick',ytickloc,'XTickLabel',yticklabels)

%set(h1,'YTick',varticks,'YTickLabel',varticklab)
%colorbar('horiz')

str1=num2str(nanmean(var4),'%5.2f\n');
str2=num2str(nanmedian(var4),'%5.2f\n');
str3=num2str(nanstd(var4),'%5.2f\n');

 str=['mean=',str1,', median=',str2,', std=',str3];
text(lon1+0.05,lat2-0.05,'Med Model');
text(lon2-0.5,lat2-0.05,str);
 
pause(3);
  
%figure;
subplot(326)

ii=1;
for n=1:size(lon);
   if( ~isnan(var_m1(n))  & ~isnan(var(n)) & ~isnan(var_m2(n)) & ~isnan(var_m3(n)) & ~isnan(var_m4(n)) );
          
    var5(ii)=var_m4(n);
    ii=ii+1;
colori=(log(var_m4(n))-ivarmin)/varscale+1
icol1=floor(colori);icol2=icol1+1;
if(icol1<1);icol1=1;end;if(icol2<1);icol2=1;end;
if(icol1>length(map));icol1=length(map);end;if(icol2>length(map));icol2=length(map);end;
colora=colori-icol1;
co=colora*map(icol2,:)+(1-colora)*map(icol1,:);
h=plot(lon(n),lat(n),'Color',co,'Marker','.','MarkerSize',20);
hold on;
end;
end;

pause(3);

hold on;
plot(coastMed(:,1),coastMed(:,2),'k');
hold on;
axis equal;axis tight;
%plot(lon(k,is,kz),lat(k,is,kz),'k+','MarkerSize',5)
set(gca,'XLim',[lon1 lon2],'YLim',[lat1 lat2]);
caxis([varmin varmax]);
colormap(jet)
%h1=colorbar('vertic');
%set(h1,'YTick',ytickloc,'YTickLabel',yticklabels)
h1=colorbar('horiz');
set(h1,'XTick',ytickloc,'XTickLabel',yticklabels)

%set(h1,'YTick',varticks,'YTickLabel',varticklab)
%colorbar('horiz')

str1=num2str(nanmean(var5),'%5.2f\n');
str2=num2str(nanmedian(var5),'%5.2f\n');
str3=num2str(nanstd(var5),'%5.2f\n');

 str=['mean=',str1,', median=',str2,', std=',str3];
text(lon1+0.05,lat2-0.05,'Med Model');
text(lon2-0.5,lat2-0.05,str);
 


 
 varAll=[var1;var2;var3;var4;var5];
g=[ones(size(var1));2*ones(size(var2));3*ones(size(var3));4*ones(size(var4));5*ones(size(var5))];

xtl={'Data';'Run0';'Run1';'Run2';'Run3'};
 
pause(3);

figure
%subplot(222)
 boxplot(varAll(:),g(:))
 hold on;
 %plot(1,nanmean(var1),'dr');
 % hold on;
 %plot(1,nanmean(var2),'dr');
 set(gca,'XtickLabels',xtl);
 set(gca,'YLim',[0 0.6])
 title('Microplastics 0.3-5mm (#/m2)','fontsize',12);

 %Med, G.Lion, Ligurian, Barearic,Tyrrhenian,Sicily,Ionian,N. Adriatic,S.
 %Adriatic,Silician Sea
 lonb1=[-7,3,6.5,1,9,11,16.5,12,15,33.5];
     lonb2=[36,6,10.5,9,15.5,13,22,15,19.5,36];
     latb1=[30,42,43,38,38,36,38,43.5,40.6,35.5];
     latb2=[46,44,44.5,42,43,38,40.5,46,43,37];
     
     
  clear var1;clear var2;clear var3;clear varAll    
  xtl={'Data';'Model'};
  
  pause(3);
  
  figure
 for i=1:10;
 clear varAll;clear var1;clear var2;
 clear var;clear var_m1;clear var_m2;clear lon;clear var1;clear var2;clear var3;  
 lon1=lonb1(i);lon2=lonb2(i);lat1=latb1(i);lat2=latb2(i);
clear k;
k=find(llon>lon1 & llon<lon2 & llat>lat1 &llat<lat2);
var=vvar(k,ivar);lon=llon(k);lat=llat(k);var_m1=vvar_model1(k,ivar);var_m2=vvar_model2(k,ivar);
ii=1;
for n=1:size(lon);
if(~isnan(var_m1(n)) &  ~isnan(var(n)) & ~isnan(var_m2(n)) );
    var1(ii)=var(n);
    var2(ii)=var_m1(n);
    var3(ii)=var_m2(n);
ii=ii+1;
end;
end;
varb(i,1)=nanmedian(var1(:));
varb(i,2)=nanmedian(var2(:));
varb(i,3)=nanmedian(var3(:));
varb2(i,1)=nanmean(var1(:));
varb2(i,2)=nanmean(var2(:));
varb2(i,3)=nanmean(var3(:));


varAll=[var1;var2;var3];
g=[ones(size(var1));2*ones(size(var2));3*ones(size(var3))];
%figure
hold on
subplot(2,5,i)
 boxplot(varAll(:),g(:))
  set(gca,'XtickLabels',xtl);
 set(gca,'YLim',[0 1])
 %title('Microplastics 0.3-5mm (#/m2)','fontsize',12);
 end;
 
 pause(3);
 
 figure;
bar(varb2)
legend('Data','Model')
xtl={'MED';'G.Lion';'Ligurian';'Balearic';'Tyrrhenian';'Sicily';'Ionian';'N.Adriatic';'S.Adriatic';'Silician'};
 set(gca,'XtickLabels',xtl);
title('Microplastics 0.3-5mm (#/m2)','fontsize',12);
