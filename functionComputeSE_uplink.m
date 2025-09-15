function [SE_MR,SE_RZF,SE_MMSE,SINR_MR,SINR_RZF,SINR_MMSE] = functionComputeSE_uplink(Hhat,C,D,tau_c,tau_p,nbrOfRealizations,N,K,L,p,eps)
%Compute uplink SE for different receive combining schemes using 
%Theorem 4.1 in 
%
%Emil Bjornson, Jakob Hoydis and Luca Sanguinetti (2017), 
%"Massive MIMO Networks: Spectral, Energy, and Hardware Efficiency", 
%Foundations and Trends in Signal Processing: Vol. 11, No. 3-4, 
%pp. 154-655. DOI: 10.1561/2000000093.
%
%INPUT:
%Hhat              = Matrix with dimension N*L x nbrOfRealizations x K
%                    where (:,n,k) is the estimated collective channel from
%                    all BSs to UE k at channel realization n.
%R                 = Matrix with dimension N x N x L x K where
%                    (:,:,l,k) is the spatial correlation matrix between BS
%                    l and UE k in setup n, normalized by the noise power
%B                 = Matrix with dimension N x N x L x K where
%                    (:,:,l,k) is the spatial correlation matrix of the
%                    estimate between AP l and UE k in setup n, normalized
%                    by the noise power
%D                 = Matrix with dimension K x 1 containing the
%                    index of the L that serves a particular UE
%tau_c             = Length of the coherence block
%tau_p             = Length of pilot sequences and number of UEs per cell
%nbrOfRealizations = Number of channel realizations
%N                 = Number of antennas per AP
%K                 = Total number of UEs
%L                 = Number of APs 
%p                 = Uplink transmit power per UE (same for everyone)
%
%OUTPUT:
%SE_MR    = K x 1 matrix where the k:th element is the uplink SE of UE k
%           achieved with MR combining 
%SE_RZF   = Same as SE_MR but with RZF combining
%SE_MMMSE = Same as SE_MR but with M-MMSE combining



%Store identity matrices of different sizes
eyetaup = eye(tau_p);
eyeN = eye(N);

%Compute the pre-log factor (normalized with number of channel realizations)
%assuming only uplink transmission
prelogFactor = (1-(tau_p/tau_c));

%Prepare to store simulation results
SE_MR = zeros(K,1);
SINR_MR=zeros(K,1);

if nargout > 1
    SE_RZF = zeros(K,1);
    SINR_RZF=zeros(K,1);

    
end

if nargout > 2
    SE_MMSE = zeros(K,1);
    SINR_MMSE=zeros(K,1);

    

end
 %Compute sum of the estimation error correlation matrices at every AP
    

%% NEW POWER

newp=p*(1-eps^2);

Dp = diag(p);


%% Go through all channel realizations
for n = 1:nbrOfRealizations
    
    %Go through all APs
    for l = 1:L
        
        
        %Extract channel estimates from all UEs to AP l
        Hhatallj = reshape(Hhat((l-1)*N+1:l*N,n,:),[N K]);
        %Hhatallj = reshape(Hhat(:,n,:),[N*L K]);

        
        %Extract which UEs are served by the L
        servedUEs = find(D(l,:)==1);
       
        Cserved = sum(C(:,:,l,servedUEs),4);


        %Compute MR combining
        V_MR = Hhatallj(:,servedUEs);
        
        if nargout > 1 %Compute RZF combining
            V_RZF =(p*(V_MR*V_MR') + eyeN)\V_MR;
        end
        
        if nargout > 2 %Compute MMSE combining
            V_MMSE = (p*(Hhatallj*Hhatallj'+Cserved)+eyeN)\V_MR;
        end
        

        
      
     
        
        
        %Go through all UEs 
        for ind = 1:length(servedUEs)
            
            %Extract UE index
            k = servedUEs(ind);
                        
            %%MR combining
            v = V_MR(:,ind); %Extract combining vector
            
            %Compute numerator and denominator of the effective SINR
            numerator = p*abs(v'*Hhatallj(:,k))^2;
            denominator = p*sum(abs(v'*Hhatallj).^2) +v'*(Cserved+eyeN)*v - (1-eps^2)*numerator;

            %Compute  SINR for MR
            SINR_MR(k)=SINR_MR(k)+ real(numerator/denominator)/nbrOfRealizations;
            
                       
            %%RZF combining
            if nargout > 1
                
                v = V_RZF(:,ind); %Extract combining vector
                
                %Compute numerator and denominator of the effective SINR
                numerator = p*abs(v'*Hhatallj(:,k))^2;
                denominator = p*sum(abs(v'*Hhatallj).^2) +v'*(Cserved+eyeN)*v -(1-eps^2)*numerator;

                %Compute  SINR for RZF
                SINR_RZF(k)= SINR_RZF(k) + real(numerator/denominator)/nbrOfRealizations;
            
            end
            
            %%M-MMSE combining
            if nargout > 2

                v = V_MMSE(:,ind); %Extract combining vector
                
                %Compute numerator and denominator of the effective SINR
                numerator = p*abs(v'*Hhatallj(:,k))^2;
                denominator = p*sum(abs(v'*Hhatallj).^2) +v'*(Cserved+eyeN)*v - (1-eps^2)*numerator;

                
                %Compute  SINR for MMMSE
                SINR_MMSE(k)= SINR_MMSE(k) + real(numerator/denominator)/nbrOfRealizations;
                    
            end
            
        end
        
    end
    
end





%%%Compute SE
               
%Compute instantaneous SE for one channel realization
SE_MR = prelogFactor*(log2(1+SINR_MR));


%%RZF combining
if nargout > 1


    %Compute instantaneous SE for one channel realization
    SE_RZF = prelogFactor*(log2(1+SINR_RZF));

end


%%M-MMSE combining
if nargout > 2

    %Compute instantaneous SE for one channel realization
    SE_MMSE = prelogFactor*(log2(1+SINR_MMSE));
    
end