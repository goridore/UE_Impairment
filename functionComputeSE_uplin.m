function [SE_MR,SE_RZF,SE_MMMSE] = functionComputeSE_uplink(Hhat,R,B,D,tau_c,tau_p,nbrOfRealizations,N,K,L,p,eps)
%Compute UL SE for different receive combining schemes using the capacity
%bound in Proposition 1 for the centralized schemes and the capacity bound
%in Propostion 2 for the distributed schemes.
%
%This function was developed as a part of the paper:
%
%Emil Bjornson, Luca Sanguinetti, “Scalable Cell-Free Massive MIMO
%Systems,” IEEE Transactions on Communications, vol. 68, no. 7, pp.
%4247-4261, July 2020.
%
%Download article: http://arxiv.org/pdf/1908.03119
%
%This is version 1.1 (Last edited: 2020-12-06)
%
%License: This code is licensed under the GPLv2 license. If you in any way
%use this code for research that results in publications, please cite our
%paper as described above.
%
%INPUT:
%Hhat              = Matrix with dimension L*N  x nbrOfRealizations x K
%                    where (:,n,k) is the estimated collective channel to
%                    UE k in channel realization n.
%H                 = Matrix with dimension L*N  x nbrOfRealizations x K
%                    with the true channel realizations. The matrix is
%                    organized in the same way as Hhat.
%D                 = Matrix with dimension L x K where (l,k) is one if AP l
%                    serves UE k and zero otherwise
%B                 = Matrix with dimension N x N x L x K where (:,:,l,k) is
%                    the spatial correlation matrix of the estimate between
%                    AP l and UE k in setup n, normalized by noise
%C                 = Matrix with dimension N x N x L x K where (:,:,l,k) is
%                    the spatial correlation matrix of the channel
%                    estimation error between AP l and UE k in setup n,
%                    normalized by noise 
%tau_c             = Length of coherence block
%tau_p             = Length of pilot sequences
%nbrOfRealizations = Number of channel realizations
%N                 = Number of antennas per AP
%K                 = Number of UEs per cell
%L                 = Number of APs
%p                 = Uplink transmit power per UE (same for everyone)
%R                 = Matrix with dimension N x N x L x K where (:,:,l,k) is
%                    the spatial correlation matrix between AP l and UE k
%                    in setup n, normalized by noise
%pilotIndex        = Vector containing the pilot assigned to each UE
%
%OUTPUT:
%SE_MR              = Vector with the SE achieved with MR combining
%SE_LP_MMSE         = Same as SE_MR but with LP-MMSE combining
%SE_P_MMSE          = Same as SE_MR but with P-MMSE combining
%SE_MMSE            = Same as SE_MR but with MMSE combining


%Store the N x N identity matrix
eyeN = eye(N);

%Compute the prelog factor assuming only downlink data transmission
prelogFactor = (1-tau_p/tau_c);






%Prepare to store simulation results
SE_MR = zeros(K,1);

if nargout > 1
    SE_RZF = zeros(K,1);
end

if nargout > 2
    SE_MMMSE = zeros(K,1);
    
end

%Compute sum of the estimation error correlation matrices at every BS
Cserved = sum(R-B,4);
%% NEW POWER

newp=p*(1-eps^2);




%% Go through all channel realizations
for n = 1:nbrOfRealizations
    
    
   

    
    %Go through all APs
    for l = 1:L
        
        
        %Extract channel estimates from all UEs to AP l
        Hhatallj = reshape(Hhat((l-1)*N+1:l*N,n,:),[N K]);
        
        %Extract which UEs are served by AP l
        servedUEs = find(D(l,:)==1);
        
        
        %Compute MR combining
        V_MR = Hhatallj(:,servedUEs);
        
        if nargout > 1 %Compute LP-MMSE combining
            V_RZF =(p*(V_MR'*V_MR)+eyeN)\V_MR;
        end
        
          if nargout > 2 %Compute M-MMSE combining
            V_MMMSE = (p*(Hhatallj*Hhatallj')+Cserved+eyeN)\V_MR;
          end
        
        %Go through all UEs served by the AP
        for ind = 1:length(servedUEs)
            
            %Extract UE index
            k = servedUEs(ind);
            
            
             %%MR combining
            v = V_MR(:,ind); %Extract combining vector
            
            %Compute numerator and denominator of the effective SINR
            numerator = newp*abs(v'*Hhatallj(:,k))^2;
            denominator = p*norm(v'*Hhatallj)^2 + v'*(Cserved+eyeN)*v - numerator;
            
            %Compute instantaneous SE for one channel realization
            SE_MR(k) = SE_MR(k) + prelogFactor*real(log2(1+numerator/denominator));
            
            
            %%RZF combining
            if nargout > 1
                
                v = V_RZF(:,ind); %Extract combining vector
                
                %Compute numerator and denominator of the effective SINR
                numerator = newp*abs(v'*Hhatallj(:,k))^2;
                denominator = p*norm(v'*Hhatallj)^2 + v'*(Cserved+eyeN)*v - numerator;
                
                %Compute instantaneous SE for one channel realization
                SE_RZF(k) = SE_RZF(k) + prelogFactor*real(log2(1+numerator/denominator));
                
            end
            
            
            %%M-MMSE combining
            if nargout > 2
                
                v = V_MMMSE(:,ind); %Extract combining vector
                
                %Compute numerator and denominator of the effective SINR
                numerator = newp*abs(v'*Hhatallj(:,k))^2;
                denominator = p*norm(v'*Hhatallj)^2 + v'*(Cserved+eyeN)*v - numerator;
                
                %Compute instantaneous SE for one channel realization
                SE_MMMSE(k) = SE_MMMSE(k) + prelogFactor*real(log2(1+numerator/denominator));
                
            end
            
        end
        
    end
    
    
  
    
    
   
        
end



