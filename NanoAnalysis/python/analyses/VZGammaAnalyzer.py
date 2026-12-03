from PhysicsTools.NanoAODTools.postprocessing.framework.datamodel import Collection
from ZZAnalysis.NanoAnalysis.tools import getLeptons, get_genEventSumw

from VVXAnalysis.NanoAnalysis.EventAnalyzer import EventAnalyzer
from VVXAnalysis.NanoAnalysis.Histogrammer import *
from VVXAnalysis.NanoAnalysis.Regions import Flags as Regions

from enum import IntFlag

from ROOT import TDatabasePDG
import itertools

class VZGammaAnalyzer(EventAnalyzer, analysis_name="VZGammaAnalyzer"):

    
    def __init__(self, regions):
        super().__init__(regions)
                    
        
    def analyze(self):
       #=======================
       #Eventi iniziali e altro
       #=======================
       #results viene modificato da self.SignalRegion
       #l'elemento 0 è atLeastTwoJetLoose, elemento 1 moreThanTwoJetLoose,3 e 4 come 1 e 2 senza taglio sulla massa
        Results=[False, False,False,False]
        Algos=["WorZ","BetweenWandZ","Max_pt"]

        self.CutPlotter("Gen",0)
        self.CutPlotter("Reco",0)

      #===========
      #Collections
      #===========
        self.LoadCollections()
        SDPass, bestJetsSD, bestJetsSDNoMass=self.SignalDefinition(self.GenLeptons,self.GenPhotons,self.GenJets,self.GenQuark)
        SRPass, bestJetsSR, bestJetsSRNoMass=self.SignalRegion(self.Leptons,self.Photons,self.Jets,self.ZCands,self.bestZIdx,SDPass,Results)
     
        if (len(bestJetsSR)>0):
             self.hEvent.fill1D("len(bestJetsSr) when !=0","len(bestJetsSr) when !=0",9,-0.5,8.5,len(bestJetsSR),self.weight)
        if (len(bestJetsSD)>0):
             self.hEvent.fill1D("len(bestJetsSd) when !=0","len(bestJetsSd) when !=0",9,-0.5,8.5,len(bestJetsSD),self.weight)

        
        
      #jet multiplicity [da controllare]
        
        if(SRPass==True and SDPass==True and Results[0]==True):
          jet_mult=0
          if (Results[1]==True): jet_mult=1
          self.hEvent.fill1D("Jet Multiplicity","Jet Multiplicity" ,2 , -0.5, 1.5, jet_mult, self.weight)

        if(SRPass==True and SDPass==True and Results[2]==True):
                  jet_mult1=0
                  if (Results[3]==True): jet_mult1=1
                  self.hEvent.fill1D("Jet Multiplicity(nomasscut)","Jet Multiplicity(nomasscut)" ,2 , -0.5, 1.5, jet_mult1, self.weight)  
       #eff algo

        for i in range (0,3):
          if(SRPass==True and SDPass==True and Results[1]==True):
               bestJetPairSR=self.bestJetPairAlgorithm(bestJetsSR,Algos[i])
               bestJetPairSD=self.bestJetPairAlgorithm(bestJetsSD,Algos[i])
               algo_eff=0
               if((bestJetPairSR[0].DeltaR(bestJetPairSD[0]))<0.4):
                    if((bestJetPairSR[1].DeltaR(bestJetPairSD[1]))<0.4): algo_eff=1
               if (algo_eff==0):
                    if((bestJetPairSR[0].DeltaR(bestJetPairSD[1]))<0.4):
                         if((bestJetPairSR[1].DeltaR(bestJetPairSD[0]))<0.4): algo_eff=1
               self.hEvent.fill1D("Gen-Reco Match fratto is SD and SR and Twojetloose"+" "+ Algos[i], "Gen-Reco Match fratto is SD and SR and Twojetloose"+" "+ Algos[i],2 , -0.5, 1.5, algo_eff, self.weight)                 

        for i in range (0,3):
          if(SRPass==True and SDPass==True and Results[3]==True):
               bestJetPairSR=self.bestJetPairAlgorithm(bestJetsSRNoMass,Algos[i])
               bestJetPairSD=self.bestJetPairAlgorithm(bestJetsSDNoMass,Algos[i])
               algo_eff=0
               if((bestJetPairSR[0].DeltaR(bestJetPairSD[0]))<0.4):
                    if((bestJetPairSR[1].DeltaR(bestJetPairSD[1]))<0.4): algo_eff=1
               if (algo_eff==0):
                    if((bestJetPairSR[0].DeltaR(bestJetPairSD[1]))<0.4):
                         if((bestJetPairSR[1].DeltaR(bestJetPairSD[0]))<0.4): algo_eff=1
               self.hEvent.fill1D("NoMass Gen-Reco Match fratto is SD and SR and Twojetloose"+" "+ Algos[i], "NoMass Gen-Reco Match fratto is SD and SR and Twojetloose"+" "+ Algos[i],2 , -0.5, 1.5, algo_eff, self.weight)                    
             
        '''      
       #SR sel
        if(SDPass==True):
             sr_sel=0
             if (SRPass==True and Results[0]):
                  sr_sel=1
             self.hEvent.fill1D("SR selection","SR selection" ,2 , -0.5, 1.5, sr_sel, self.weight)     
             
             
        

     

        #=============================================
        #Esistono due jet loose ma vengono mismatchati
        #=============================================


        if(sigDefPass==True and sigRegPass==True):
             twoJetLoosetoSDSRMatch=0
             if(bestJetsSR[0].DeltaR(bestJetsSR[0])<0.4):
                  if (bestJetsSR[1].DeltaR(bestJetsSR[1])<0.4):
                       twoJetLoosetoSDSRMatch=1
             if (bestJetsSR[0].DeltaR(bestJetsSR[1])<0.4):
                  if (bestJetsSR[1].DeltaR(bestJetsSR[0])<0.4):
                       twoJetLoosetoSDSRMatch=1
             self.hEvent.fill1D("twoJetLoosetoSDSRMatch", "twoJetLoosetoSDSRMatch",2 , -0.5, 1.5, twoJetLoosetoSDSRMatch, self.weight)               
               '''     



        

        

    #================
    #Useful functions
    #================

    def LoadCollections(self):
         if self.analyzeMC:
            self.GenParts=Collection(self.event,'GenPart')
            self.GenPhotons=[p for p in self.GenParts if p.pdgId==22 and p.status==1 and (p.statusFlags & GenStatusFlag.SEL)==GenStatusFlag.SEL ]
            self.GenLeptons=[p for p in self.GenParts if (abs(p.pdgId)==11 or abs(p.pdgId)==13) and p.status == 1 and (p.statusFlags & GenStatusFlag.SEL) == GenStatusFlag.SEL]
            self.GenJets=Collection(self.event,'GenJet')
            self.GenQuark=[p for p in self.GenParts if ((0<abs(p.pdgId)<7) and p.status==23 and (p.statusFlags & GenStatusFlag.QUARK_SEL) == GenStatusFlag.QUARK_SEL)]
        
         self.event.SetBranchStatus("*ZCand*", 1)
         self.event.SetBranchStatus("bestZIdx", 1)
        
         self.Photons=Collection(self.event,'Photon')
         #self.Leptons=Collection(self.event,'Lepton')
         self.Leptons=self.leptons
         self.ZCands=Collection(self.event, 'ZCand')
         self.Jets=Collection(self.event, 'Jet')
         self.bestZIdx = self.event.bestZIdx 

    def CutPlotter(self,Level,Number):
         EtichetteTagliSignalDef=["Total Events","GenStatusFlag","NQuarks","LeptonCut","PhotonPtEta", "JetKine", "JetIso","JetMassandPhIso"]
         EtichetteTagliSignalReg=["Total Events","Trigger and L2P","LeptonCut","ElectronVeto and WP90","PhotonPtEta", "JetIdLoose", "KinJetCuts","JetMassCut"]
         if Level=="Gen":
               self.hEvent.fill1D_label("Eventi per taglio (SD)","Eventi per taglio (SD)",EtichetteTagliSignalDef,EtichetteTagliSignalDef[Number],self.weight)
         if Level=="Reco":
              self.hEvent.fill1D_label("Eventi per taglio (SR)","Eventi per taglio (SR)",EtichetteTagliSignalReg,EtichetteTagliSignalReg[Number],self.weight)

    #=================
    #Signal Definition
    #=================


    def SignalDefinition(self,genLeptons,genPhotons,genJets,genQuarks):
         bestJetsSD=[]
         bestJetsSDNoMass=[]
         isSignal=False

         if not self.analyzeMC: return isSignal, bestJetsSD, bestJetsSDNoMass

         self.CutPlotter("Gen",1)

         #prima del taglio sui gen quark

         if self.leptonIsSignal(genLeptons,"Gen")==True:
              ZMassBeforeNQuark=(genLeptons[0].p4()+genLeptons[1].p4()).M()
              self.hEvent.fill1D("ZMassSD Before NQuark","ZmassSD Before NQuark",45,30,155,ZMassBeforeNQuark,self.weight)



         #taglio su nQuark

         if len(genQuarks)<2: return isSignal, bestJetsSD, bestJetsSDNoMass
         self.CutPlotter("Gen",2)
         self.hEvent.fill1D("NGenQuarksCut","NGenQuarksCut",11,-0.5,10.5,len(genQuarks),self.weight)
         



         #Tagli sui leptoni
         if self.leptonIsSignal(genLeptons,"Gen")==False: return isSignal, bestJetsSD, bestJetsSDNoMass
         self.CutPlotter("Gen",3)
         ZMassSD=(genLeptons[0].p4()+genLeptons[1].p4()).M()
         self.hEvent.fill1D("nleptonssignal","nleptonssignal",7,-0.5,6.5,len(genLeptons),self.weight)
         #Massa inv bosone Z
         self.hEvent.fill1D("ZMassSD","ZmassSD",45,30,155,ZMassSD,self.weight)

         #tagli sui fotoni

         kinCutPhotonsSD=self.photonkinCut(genPhotons)
         if len(kinCutPhotonsSD)==0: return isSignal, bestJetsSD, bestJetsSDNoMass
         self.CutPlotter("Gen",4)

         #jet

         kinCutJetsSD=self.jetKinCut(genJets)

         if len(kinCutJetsSD)<2: return isSignal,bestJetsSD, bestJetsSDNoMass
         self.CutPlotter("Gen",5)

         self.hEvent.fill1D("lengenLepBeforeDisamb","lengenLepBeforeDisamb",12,-0.5,11.5,len(genLeptons),self.weight)
         survPhotonSD,discardPhotonsSD,disambJetSD, discardJetSD=self.jetDisambiguate(kinCutJetsSD,kinCutPhotonsSD,genLeptons,"Gen")
         
         #jetcleaning vs disambiguation
         cleanJets=self.jetCleaning(kinCutJetsSD,kinCutPhotonsSD,genLeptons)
         self.hEvent.fill1D("lendisamjets","lendisamjets",12,-0.5,11.5,len(disambJetSD),self.weight)
         self.hEvent.fill1D("lencleanjets","lencleanejets",12,-0.5,11.5,len(cleanJets),self.weight)
         
         #discard vs surviving ph
         self.hEvent.fill1D("lenkincutphafterphcut","lenkincutphafterphcut",12,-0.5,11.5,len(kinCutPhotonsSD),self.weight)
         self.hEvent.fill1D("lensurvphSD","lensurvphSD",12,-0.5,11.5,len(survPhotonSD),self.weight)
         self.hEvent.fill1D("discardphSD","discardphSD",12,-0.5,11.5,len(discardPhotonsSD),self.weight)

         if len(disambJetSD)<2: return isSignal,bestJetsSD, bestJetsSDNoMass

         self.CutPlotter("Gen",6)
         
         #checking because there is no safety for len() inside jetmasscut
         #self.hEvent.fill1D("lendisamjetbeformass","lendisamjetsbeforemass",12,-0.5,11.5,len(disambJetSD),self.weight)
         massCutCheck, kinMassCutJetsSD=self.jetMassCut(disambJetSD)
         bestJetsSDNoMass=disambJetSD

         if massCutCheck==False or len(survPhotonSD)==0: return isSignal,bestJetsSD, bestJetsSDNoMass

         #check
         self.hEvent.fill1D("JetPtSD","JetPtSD",45,15,155,kinMassCutJetsSD[0].pt,self.weight)
     
         self.CutPlotter("Gen",7)


         isSignal=True
         bestJetsSD=kinMassCutJetsSD
         
         return isSignal, bestJetsSD, bestJetsSDNoMass

    def SignalRegion(self,Leptons,Photons,Jets,ZCands,bestZIdx,IsSD,Results):
         bestJetsSR=[]
         bestJetsSRNoMass=[]
         isReg=False

         self.hEvent.fill1D("len(Jets)","len(Jets)",12,-0.5,11.5,len(Jets),self.weight)

         if not self.event.HLT_passZZ4l: return isReg, bestJetsSR, bestJetsSRNoMass
         self.CutPlotter("Reco",1)


         #leptoni
         self.hEvent.fill1D("len(ZCands)","len(ZCands)",12,-0.5,11.5,len(ZCands),self.weight)
         if len(ZCands)==0 or bestZIdx<0: return isReg,bestJetsSR,bestJetsSRNoMass
         theZ=ZCands[bestZIdx]
         ZMassPass, ZCandLeptons=self.ZCandMassCut(theZ, Leptons)
         if ZMassPass==False: return isReg, bestJetsSR, bestJetsSRNoMass
         kinCutLepSR=self.leptonKinCut(ZCandLeptons)
         if len(kinCutLepSR)!=2: return isReg, bestJetsSR,bestJetsSRNoMass

              


         #if self.leptonIsSignal(Leptons,"Reco")==False: return isReg, bestJetsSR, bestJetsSRNoMass

         self.CutPlotter("Reco",2)

         #fotoni
         truePhotons=self.photonIdCut(Photons)
         passedVeto, vetoPhotons=self.electronVeto(truePhotons)
         if not passedVeto: return isReg, bestJetsSR, bestJetsSRNoMass
         self.CutPlotter("Reco",3)
         

         kinCutPhotonsSR=self.photonkinCut(vetoPhotons)
         if len(kinCutPhotonsSR)==0: return isReg, bestJetsSR, bestJetsSRNoMass
         self.CutPlotter("Reco",4)
         self.hEvent.fill1D("len(Jets)afterPhotonkine","len(Jets)afterPhotonkine",12,-0.5,11.5,len(Jets),self.weight)
         #jets
         JetsIdCut=self.JetIdCut(Jets)
         if len(JetsIdCut)==0: return isReg, bestJetsSR, bestJetsSRNoMass
         self.hEvent.fill1D("len(JetIdCut)","len(JetIdCut)",12,-0.5,11.5,len(JetsIdCut),self.weight)
         self.CutPlotter("Reco",5)
         

         survPhotonSR,discardPhotonsSR,cleanedJetsSR, discardJetSR=self.jetDisambiguate(JetsIdCut,kinCutPhotonsSR,kinCutLepSR,"Reco")
         #self.hEvent.fill1D("len(Jets)afterdeltaR","len(Jets)afterDeltaR",12,-0.5,11.5,len(cleanedJetsSR),self.weight)

         kinCutJetsSR=self.jetKinCut(cleanedJetsSR)
         self.hEvent.fill1D("len(Jets)afterkine","len(Jets)afterkine",12,-0.5,11.5,len(kinCutJetsSR),self.weight)
         if len(kinCutJetsSR)<2: return isReg, bestJetsSR, bestJetsSRNoMass
         self.CutPlotter("Reco",6)
         
         massCutCheck, kinMassCutJetsSR=self.jetMassCut(kinCutJetsSR)
         self.hEvent.fill1D("len(Jets)afterkinmass","len(Jets)afterkinmass",12,-0.5,11.5,len(kinMassCutJetsSR),self.weight)
         if len(kinMassCutJetsSR)>=2: Results[0]=True
         if len(kinMassCutJetsSR)>2: Results[1]=True
         #no mass cut
         if len(kinCutJetsSR)>=2: Results[2]=True
         if len(kinCutJetsSR)>2: Results[3]=True
         bestJetsSRNoMass=kinCutJetsSR
         if massCutCheck==False or len(survPhotonSR)==0: return isReg, bestJetsSR, bestJetsSRNoMass
         
         self.CutPlotter("Reco",7)
         
         isReg=True
         bestJetsSR=kinMassCutJetsSR
         
         
         if (IsSD==True): self.hEvent.fill1D("#Jets post cuts SD and SR", "#Jets post cuts SD and SR", 11, -0.5, 10.5, len(kinMassCutJetsSR), self.weight)

         return isReg, bestJetsSR, bestJetsSRNoMass



         

         
         




         
         
         



    #=====================
    # SIGNAL DEF FUNCTIONS
    #=====================

    def photonkinCut(self,Photons):
            CutPhotons=[p for p in Photons if abs(p.eta)<2.4 and p.pt>20 ]   
            return CutPhotons
              
    def leptonKinCut(self,Leptons):
           firstCutLeptons=[p for p in Leptons if p.pt>10 and abs(p.eta)<2.5]
           return firstCutLeptons           

    def leptonIsSignal(self,Leptons,Reg): 
         kineLeptons=self.leptonKinCut(Leptons)
         if (len(kineLeptons)==2 ):
              if(kineLeptons[0].pdgId==-kineLeptons[1].pdgId):
               ZMass=(kineLeptons[0].p4()+kineLeptons[1].p4()).M()
               if (50<ZMass<120):
                    if(kineLeptons[0].pt>20 or kineLeptons[1].pt>20):
                         if (Reg=="Gen"):
                              self.hEvent.fill1D("ZMassinfuncSD","ZMassinfuncSD",50,30,150,ZMass,self.weight) 
                         if (Reg=="Reco"):
                              self.hEvent.fill1D("ZMassinfuncSR","ZMassinfuncSR",50,30,150,ZMass,self.weight) 
                         return True
         else:
              return False

         
                 
    def jetKinCut(self,Jets):
          kinJet = [j for j in Jets if j.pt>30 and abs(j.eta)<4.7]
          return kinJet
    
    def jetMassCut(self,Jets):
          jetMassCutPassed=[]
          for j1,j2 in itertools.combinations(Jets,2):
            jetMass=(j1.p4()+j2.p4()).M()
            if (50<jetMass<120): 
                  jetMassCutPassed.append(j1)
                  jetMassCutPassed.append(j2)
                  self.hEvent.fill1D("JetMassSDorSR","JetmassSDorSR",110,30,150,jetMass,self.weight)                        
          jetMassCutPassed=list(set(jetMassCutPassed))  
          #self.hEvent.fill1D("len(jetmasspassed)","len(jetmasspassed)",6,-0.5,5.5,len(jetMassCutPassed),self.weight) 
          if len(jetMassCutPassed)==0: return False,jetMassCutPassed
          self.hEvent.fill1D("njetsinSRorSD","njetsinSRorSD",11,-0.5,10.5,len(jetMassCutPassed),self.weight)
          return True, jetMassCutPassed

        
    #Achtung! This cut is imprecise
    def jetCleaning(self,Jets,Photons,Leptons):
          cleanJets=[p for p in Jets if all(p.DeltaR(l)>0.5 for l in Leptons) and all(p.DeltaR(g)>0.5 for g in Photons)]
          return cleanJets

    def jetDisambiguate(self,Jets,Photons,Leptons, Level):
         NoLepJets=[j for j in Jets if all(j.DeltaR(l)>0.5 for l in Leptons)]
         NoLepPhotons=[p for p in Photons if all(p.DeltaR(l)>0.5 for l in Leptons)]
         if Level=="Gen":
              self.hEvent.fill1D("nolepphSD","nolepphSD",12,-0.5,11.5,len(NoLepPhotons),self.weight)
         survivingJets=[]
         discardedjets=[]

         for j in NoLepJets:
              if any(j.DeltaR(p)<0.1 for p in NoLepPhotons):
                   discardedjets.append(j)
              else:
                   survivingJets.append(j)

         survivingPhotons=[]
         discardedPhotons=[]

         for p in NoLepPhotons:
              if any(p.DeltaR(j)<0.5 for j in survivingJets):
                   discardedPhotons.append(p)
              else:
                   survivingPhotons.append(p)

         return survivingPhotons,discardedPhotons,survivingJets,discardedjets
              
    def bestJetPairAlgorithm(self,Jets,Algo="WorZ"):
          bestJets=[]
          WMassPDG = TDatabasePDG.Instance().GetParticle(24).Mass()
          ZMassPDG = TDatabasePDG.Instance().GetParticle(23).Mass()
          best_min=50
          if (Algo=="WorZ"):
                    for j1,j2 in itertools.combinations(Jets,2):
                         jetsMass=(j1.p4()+j2.p4()).M()
                         W_diff=abs(WMassPDG-jetsMass)
                         Z_diff=abs(ZMassPDG-jetsMass)
                         current_min=min(W_diff,Z_diff)
                         if (current_min<best_min):
                              best_min=current_min
                              bestJets=[j1,j2]   
          if (Algo=="BetweenWandZ"):
               halfWZ=(WMassPDG+ZMassPDG)/2.0 
               for j1,j2 in itertools.combinations(Jets,2):
                    jetsMass=(j1.p4()+j2.p4()).M()
                    current_min=jetsMass-halfWZ
                    if(current_min<best_min):
                         best_min=current_min
                         bestJets=[j1,j2]
          if (Algo=="Max_pt"):
               best_pt=0
               for j1,j2 in itertools.combinations(Jets,2):
                    current_pt=j1.pt+j2.pt
                    if(current_pt>best_pt):
                         best_pt=current_pt
                         bestJets=[j1,j2]
                                      
          return bestJets
                      
   #=====================
   # SIGNAL REG FUNCTIONS
   # ====================
                
    def electronVeto(self, Photons):
         PhotonsVetoPass=[ph for ph in Photons if (ph.cutBased >= 1 and ph.electronVeto)]
         if len(PhotonsVetoPass)<1: return False, None
         return True, PhotonsVetoPass

    def JetIdCut(self,Jets):
         JetsIdPass=[j for j in Jets if j.jetId>=2]
         return JetsIdPass

    def photonIdCut(self,Photons, Id="MVA"):
         if Id=="MVA":
              truePhotons=[ph for ph in Photons if (ph.mvaID_WP90)]
         return truePhotons

    def ZCandMassCut(self,ZCand,Leptons):
         if not 60<ZCand.mass<120: return False, []
         return True, [Leptons[ZCand.l1Idx], Leptons[ZCand.l2Idx]]
         
         

          
          
                      
            
                
class GenStatusFlag(IntFlag):
      IS_PROMPT = 1 << 0
      FROM_HARD_PROCESS = 1 << 8
      IS_FIRST_COPY = 1 << 12

      SEL = IS_PROMPT | FROM_HARD_PROCESS
      QUARK_SEL = IS_PROMPT | FROM_HARD_PROCESS | IS_FIRST_COPY
      #PH_SEL = IS_PROMPT                               


    
          


           
           
                      
                  


 


   
           
   





           
           
                      
                  

