function [SE_MMSE,GA_SE_MMSE] = computeGA_MMSE(H,Hhat,C,D,tau_c,tau_p,nbrOfRealizations,N,K,L,p,eps)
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
eyeN = eye(N);

%Compute the pre-log factor (normalized with number of channel realizations)
%assuming only uplink transmission
prelogFactor = (1-(tau_p/tau_c));

%Prepare to store simulation results


SE_MMSE = zeros(K,1);
GA_SE_MMSE=zeros(K,1);

    

 %Compute sum of the estimation error correlation matrices at every AP
    

%% NEW POWER

newp=p*(1-eps^2);

Dp = diag(p);


%% Go through all channel realizations
for n = 1:nbrOfRealizations
    
    %Go through all APs
    for l = 1:L
        
        %Extract channel realisations from all UEs to AP l
        Hallj = reshape(H((l-1)*N+1:l*N,n,:),[N K]);
        
        %Extract channel estimates from all UEs to AP l
        Hhatallj = reshape(Hhat((l-1)*N+1:l*N,n,:),[N K]);
        
        %Extract which UEs are served by the L
        servedUEs = find(D(l,:)==1);
       
        Cserved = sum(C(:,:,l,servedUEs),4);


        %Compute MR combining
        V_MR = Hhatallj(:,servedUEs);
        
        
        V_MMSE = (((Hhatallj*Dp*Hhatallj')+p*Cserved)+eyeN)\V_MR;
        

  
        %Go through all UEs 
        for ind = 1:length(servedUEs)
            
            %Extract UE index
            k = servedUEs(ind);          

            v = V_MMSE(:,ind); %Extract combining vector

            %Compute numerator and denominator of the effective SINR
            numerator = newp*abs(v'*Hhatallj(:,k))^2;
            denominator = p*sum(abs(v'*Hhatallj).^2) + norm(v)^2 - numerator;



            %Compute instantaneous SE for one channel realization
            SE_MMSE(k) = SE_MMSE(k) + prelogFactor*real(log2(1+numerator/denominator))/nbrOfRealizations;

            
        end
        
                %Compute MR combining GA
        V_MR_GA = Hallj(:,servedUEs);
        
        
        V_MMSE_GA = (((Hallj*Dp*Hallj')+p*Cserved)+eyeN)\V_MR_GA;
        
        for ind = 1:length(servedUEs)
            
            %Extract UE index
            k = servedUEs(ind);          

            v = V_MMSE(:,ind); %Extract combining vector

            %Compute numerator and denominator of the effective SINR
            numerator = newp*abs(v'*Hallj(:,k))^2;
            denominator = p*sum(abs(v'*Hallj).^2) + norm(v)^2 - numerator;

            %Compute instantaneous SE for one channel realization
            GA_SE_MMSE(k) = GA_SE_MMSE(k) + prelogFactor*real(log2(1+numerator/denominator))/nbrOfRealizations;

            
        end
        
    end
    
end
