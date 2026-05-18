

#R-Code for Heteroscedastic Ridge estimators
####-------------Mam Irum Tau paper------------####

library(MASS)

n=100
p=10
r=0.99
Delta=matrix(c( 0, 0.085, 0.219, 0.281,
		 0 , 0.083, 0.216, 0.277,
		   0 , 0.079, 0.205, 0.263, 
		   0 , 0.080, 0.207, 0.266),nrow=4,ncol=4,byrow=T)

  I=diag(p)
  N=1000                                 #Simulation runs
    
    z.sn=matrix(0,n,p)
    for (i in 1:p) {
      z.sn[,i]=rnorm(n,0,1)                       #Random no generation   
    }
    
      x=matrix(0,n,p)
      for (i in 1:p) {
        x[,i]=sqrt(1-rho^2)*z.sn[,i]+rho*z.sn[,p]    #Generating x-matrix
      }
      x=scale(x,center = TRUE,scale = TRUE)    #standardizing x-matrix
      ev=eigen(cor(x))
      e.val=ev$values
      e.vec=ev$vectors
      beta=e.vec[,which.max(e.val)]
      A=t(x)%*%x
      D=eigen(A)$vectors
      Z=x%*%D
      Ac=t(Z)%*%Z
      alpha=t(D)%*%beta
      
      #Defining Vectors
 	K=rep(0,N)
	K1=rep(0,N)
      K2=rep(0,N)
      K3=rep(0,N)
	K4=rep(0,N)
	K5=rep(0,N)
	K6=rep(0,N)
	K7=rep(0,N)
	K8=rep(0,N)
	K9=rep(0,N)


      #Defining matrices
      alphahat.ols=matrix(0,nrow = p,ncol = N)
	alphahat.wls=matrix(0,nrow = p,ncol = N)

      alphahat.HKBw=matrix(0,nrow = p,ncol = N)
      alphahat.HKB=matrix(0,nrow = p,ncol = N)
	alphahat.HKB1=matrix(0,nrow = p,ncol = N)
	
	alphahat.LWw=matrix(0,nrow = p,ncol = N)
	alphahat.LW=matrix(0,nrow = p,ncol = N)
	alphahat.LW1=matrix(0,nrow = p,ncol = N)

	alphahat.HSLw=matrix(0,nrow = p,ncol = N)
	alphahat.HSL=matrix(0,nrow = p,ncol = N)
	alphahat.HSL1=matrix(0,nrow = p,ncol = N)
	
	

            #----------------------------------------------
for (d in 1:ncol(Delta)){
          for(i in 1:N){
			      sig <- Delta[d]*apply(Z,1,sum)
                        Err<-exp(sig)
                        e <- mvrnorm(1,rep(0,n), diag(Err))


      
        y=Z%*%alpha+e
 	  B=t(x)%*%y   
	  Bc=t(Z)%*%y     
	  beta.hat=solve(A,B)
        y.hat=x%*%beta.hat
        e.res=y-y.hat
        sigma.hat=sum((e.res)^2)/(n-p)



###-------------weighted least square----------------
      	mod <- rlm(y ~ x, method="M",maxit=500)  # Robust regression
      wi <- mod$w  
      	  

#wi<-1/(c(e.res))^2
w<-diag(wi)
Aw <- t(x)%*%w%*%x
Bw<-t(x)%*%w%*%y
Acw <- t(Z)%*%w%*%Z
Bcw <- t(Z)%*%w%*%y
b.hatw <- solve(Aw, Bw)
yhatw <-(x%*%b.hatw)
e.hatw<- (y-yhatw)
ssw <- sum((e.hatw)^2)
sigma.hatww <- ssw/(n-p)  
        
       sigma.hatw<- p^(1+3/p)*sigma.hatww

#---------------------------------------------------



#--------------OLS estimator-------------------------------

	  alpha.hat <- solve(Ac, Bc)
        alphahat.ols[,i]=alpha.hat

##-----------WLS estimator ------------------

 alpha.hatw <- solve(Acw, Bcw)
 alphahat.wls[,i]<- alpha.hatw
        

##----------HKBW proposed -----------------------
 
 HKBw=p*sigma.hatw/(sum(alphahat.wls[,i]^2))
 K1[i]=HKBw
 alphahat.HKBw[,i]=solve(Acw+I*K1[i],Bcw)
       

#----------HKB 1975 Mashal (2025)------------------

         sigma.hat2=sqrt((p^(1+1/p))*(abs(max(e.res))/abs(min(e.res))))*sigma.hat
 
        HKB1=p*sigma.hat2/(sum(alphahat.ols[,i]^2))
        K2[i]=HKB1
        alphahat.HKB1[,i]=solve(Ac+I*K2[i],Bc)


##--------Weighted LWw proposed -----------

	LWw= p*sigma.hatw/(sum(e.val*alpha.hatw^2))
	K4[i]=LWw
	alphahat.LWw[,i]=solve(Acw+I*K4[i],Bcw)

##----------Lawless and Wang LW Mashal (2025) ----------

	LW1= p*sigma.hat2/(sum(e.val*alphahat.ols[,i]^2))
	K5[i]=LW1
	alphahat.LW1[,i]=solve(Ac+I*K5[i],Bc)

  
###----------------- weighted HSLw proposed  ---------------------###
    
        
        HSLw=sigma.hatw*sum((e.val* alphahat.wls[,i])^2)/(sum(e.val* alphahat.wls[,i]^2))^2
        K7[i]=HSLw
        alphahat.HSLw[,i]=solve(Acw+I*K7[i],Bcw)
        

#############-----HSL Mashal (2025) ----#########
        
        HSL1=sigma.hat2*sum((e.val*alphahat.ols[,i])^2)/(sum(e.val*alphahat.ols[,i]^2))^2
        K8[i]=HSL1
        alphahat.HSL1[,i]=solve(Ac+I*K8[i],Bc)

 

      } #End of simulation loop for N=1000 runs.
      
# its Sir recommendation to divide by (p*N)

      MSE.ols=sum((alphahat.ols-c(alpha))^2)/(p*N)
	MSE.wls=sum((alphahat.wls-c(alpha))^2)/(p*N)

      MSE.HKBw=sum((alphahat.HKBw-c(alpha))^2)/(p*N)
      MSE.HKB1=sum((alphahat.HKB1-c(alpha))^2)/(p*N)

	MSE.LWw=sum((alphahat.LWw-c(alpha))^2)/(p*N)
	MSE.LW1=sum((alphahat.LW1-c(alpha))^2)/(p*N)
	
	MSE.HSLw=sum((alphahat.HSLw-c(alpha))^2)/(p*N)
	MSE.HSL1=sum((alphahat.HSL1-c(alpha))^2)/(p*N)


      MSE=c(MSE.ols,MSE.wls,MSE.HKBw,MSE.HKB1,MSE.LWw,MSE.LW1,
	MSE.HSLw,MSE.HSL1)
      
      
      MSE=round(MSE,4)
      as.matrix(MSE)

      
    } #End of delta loop

  

