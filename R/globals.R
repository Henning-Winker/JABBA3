# variables exposed by RTMB::getAll() inside the objective (avoids R CMD check notes)
utils::globalVariables(c("logK","logr","logq","lbk","logm","logsdb","logsdi","tk","trho","logP","cdev","r.pr","K.pr","bk.pr",
  "q.pr","nq","q.uniform","est.m","m.pr","mu.m","est.sdb","sdb.ig","ig.ab","sdb.pr","spict","sdi.pr","dyn","est.k","kd.pr","catch.err",
  "TC","sdc","nmiss","miss_t","rw_t","sdf.pr","cobs","lH","logsdf","ns","Ny","stepyear","stepseason","yr1","cshare","allocF","gfac","sdb.max","ebm","eb.rem","ebcc","stI","N","lagidx","biascor","rw","rw.scale","est.rho","rho.pr","rho.fix","P.bound","K.bound",
  "sdi.bound","nst","st.type","st.t","st.pr","eb.on","nI","obs_i","obs_t","ebci","sets.q","sets.var","W","SE2","xlim","logIobs"))
# ggplot2 aesthetics in the NUTS diagnostics
utils::globalVariables(c("iter","value","chain","bin","count","lag","acf","par","x","y","xmin","xmax","ymin","ymax","v","lt",
  "flag","what","density","metric","group","rk","row","year","p","panel","class","scenario","block"))
utils::globalVariables(c("stock", "harvest"))
# variables exposed by RTMB::getAll() in the trend model
utils::globalVariables(c("y","oi","ot","se2","fe2","nA","census","vw","drift","sdp.pr","logsdp","logsdi","r","x","x1.pr","rb","nb","iid"))
# auxiliary data, prior-only and non-centred variables exposed by RTMB::getAll() in jb3_nll
utils::globalVariables(c("zP","logqA","logsdA","creep","aobs_t","aobs_i","atype","at0","ASE2","logAobs","est.qA","est.sdA",
  "est.creep","creep.pr","prior.only","nc"))
# multi-species objective (jb3ms_nll)
utils::globalVariables(c("S","Fl","lE","nC","logCobs","Csd","C_t","cell_k","cell_s","cell_f","cell_j","I_t","I_i","I_se2","I_s",
  "fs_s","fs_f","nfs","nu.pr","eta.pr","pe.corr","est.eta","est.nu","lqE","logsd_eta","logsd_nu","tcor","eta","nu"))
utils::globalVariables(c("nE","E_f","E_t","logEobs","E_se","est.sdE","logaE","creepE","logsdE"))
utils::globalVariables(c("lag_s","rho_s"))
