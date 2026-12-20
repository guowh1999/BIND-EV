
.be_id <- function(x, what) {
  if (is.null(x) || !length(x) || anyNA(x) || any(!nzchar(trimws(x))) || anyDuplicated(x))
    stop(what, " IDs must be present, nonempty and unique.", call. = FALSE)
}

bind_ev_benchmark <- function(cl_resdf, ev_bidf, meta_sub, reference = NULL,
                              out_dir = NULL, min_delta = 0.30, alpha = 0.05,
                              bind_fc = 1.5, fdr_method = c("BH", "BY")) {
  if (!all(c("Tissue", "Type") %in% names(meta_sub))) stop("Missing Tissue or Type.")
  smp <- if ("Sample" %in% names(meta_sub)) as.character(meta_sub$Sample) else rownames(meta_sub)
  .be_id(smp, "Sample")
  ids <- rownames(cl_resdf)
  .be_id(ids, "Protein")
  align <- function(z, allowed, what) {
    .be_id(rownames(z), paste(what, "protein"))
    .be_id(colnames(z), paste(what, "sample"))
    if (any(!ids %in% rownames(z)) || any(!smp %in% colnames(z)))
      stop(what, " is missing classified proteins or samples in meta_sub.", call. = FALSE)
    z <- as.matrix(z[ids, smp, drop = FALSE])
    if (!(is.numeric(z) || is.logical(z)) || anyNA(z) || !all(z %in% allowed))
      stop("Unexpected values in ", what, ". Use the original numeric matrix.")
    z
  }
  x <- align(cl_resdf, c(0, 0.5, 1), "cl_resdf")
  raw <- align(ev_bidf, c(0, 1), "ev_bidf")
  if (any(raw == 1 & x != 1)) stop("An observed value was reclassified. Check input versions.")
  tissue <- tolower(trimws(as.character(meta_sub$Tissue)))
  type <- trimws(as.character(meta_sub$Type))
  if (!all(tissue %in% c("plasma","tissue")) || !all(type %in% c("T","C")))
    stop("Expected plasma/tissue and T/C.")
  g <- list(PC = which(tissue == "plasma" & type == "T"),
            PN = which(tissue == "plasma" & type == "C"),
            TC = which(tissue == "tissue" & type == "T"),
            TN = which(tissue == "tissue" & type == "C"))
  n <- lengths(g)
  if (any(n == 0)) stop("All four groups must be present.")
  counts <- function(z) {
    ans <- do.call(cbind, lapply(g, function(j) rowSums(z[, j, drop = FALSE])))
    dimnames(ans) <- list(ids, names(g))
    ans
  }
  .be_run(counts(x > 0), counts(raw), n, reference, out_dir, min_delta,
          alpha, bind_fc, match.arg(fdr_method))
}

bind_ev_benchmark_from_results <- function(result, result_nobind = NULL, out_dir = NULL,
                                           min_delta = 0.30, alpha = 0.05, bind_fc = 1.5,
                                           fdr_method = c("BH", "BY")) {
  g <- c("PC", "PN", "TC", "TN")
  ids <- as.character(result$protein_id)
  .be_id(ids, "Protein")
  unpack <- function(z, what) {
    .be_id(z$protein_id, what)
    if (!all(c(paste0("n_", g), paste0("detected_", g)) %in% names(z)))
      stop(what, " needs the unfiltered n_* and detected_* columns for all four groups.")
    idx <- match(ids, as.character(z$protein_id))
    if (anyNA(idx)) stop(what, " lacks some classified protein IDs.")
    z <- z[idx, , drop = FALSE]
    n <- vapply(g, function(s) {
      y <- unique(z[[paste0("n_", s)]])
      if (!is.numeric(y) || length(y) != 1L || !is.finite(y) || y <= 0 || y != floor(y))
        stop("Invalid group size in ", what, ": ", s)
      as.numeric(y)
    }, numeric(1))
    d <- as.matrix(z[, paste0("detected_",g), drop = FALSE])
    if (!is.numeric(d) || any(!is.finite(d)) || any(d != floor(d)) || any(d < 0) ||
        any(sweep(d,2L,n,"-") > 0)) stop("Invalid counts in ", what)
    dimnames(d) <- list(ids, g)
    list(n=n,d=d)
  }
  input <- unpack(result,"result")
  r <- NULL
  if (!is.null(result_nobind)) {
    raw <- unpack(result_nobind,"result_nobind")
    if (!identical(input$n,raw$n) || any(raw$d > input$d))
      stop("Group sizes differ or raw detections exceed corrected counts. Check data versions.")
    r <- raw$d
  }
  .be_run(input$d, r, input$n, result, out_dir, min_delta, alpha, bind_fc, match.arg(fdr_method))
}

.be_test <- function(a,b,u,v) {
  pc <- a/u
  pn <- b/v
  pooled <- (a+b)/(u+v)
  varying <- pooled > 0 & pooled < 1
  expected <- min(u,v)*pmin(pooled,1-pooled)
  chi <- rep(1,length(a))
  chi[varying] <- stats::pchisq((pc[varying]-pn[varying])^2 /
    (pooled[varying]*(1-pooled[varying])*(1/u+1/v)), df=1, lower.tail=FALSE)
  key <- paste(a,b,sep="_")
  first <- which(!duplicated(key))
  f2 <- vapply(first, function(i) {
    if (!varying[i]) return(1)
    tab <- rbind(c(a[i],u-a[i]),c(b[i],v-b[i]))
    stats::fisher.test(tab,alternative="two.sided",conf.int=FALSE)$p.value
  },numeric(1))[match(key,key[first])]
  f1 <- stats::phyper(a-1,a+b,u+v-a-b,u,lower.tail=FALSE)
  logfc <- log2(pc/pn)
  logfc[pc==0 & pn==0] <- NA_real_
  list(chi=chi,f2=f2,f1=f1,logfc=logfc,expected=expected,varying=varying)
}

.be_run <- function(d,r,n,reference,out_dir,min_delta,alpha,bind_fc,fdr_method) {
  valid <- function(x) is.numeric(x) && length(x)==1L && is.finite(x)
  if (!valid(min_delta) || min_delta < 0 || min_delta > 1 || !valid(alpha) ||
      alpha<=0 || alpha>=1 || !valid(bind_fc) || bind_fc<1)
    stop("Require 0 <= min_delta <= 1, 0 < alpha < 1 and bind_fc >= 1.")
  ids <- rownames(d)
  m <- nrow(d)
  has_raw <- !is.null(r)
  if (!has_raw) r <- matrix(NA_real_,m,4L,dimnames=dimnames(d))
  rate <- sweep(d,2L,n,"/")
  rr <- sweep(r,2L,n,"/")
  pc <- rate[,"PC"]; pn <- rate[,"PN"]; tc <- rate[,"TC"]; tn <- rate[,"TN"]
  dp <- pc-pn; dt <- tc-tn
  dp0 <- rr[,"PC"]-rr[,"PN"]
  na_p <- 1 - (r[,"PC"]+r[,"PN"])/(n[["PC"]]+n[["PN"]])
  ps <- .be_test(d[,"PC"],d[,"PN"],n[["PC"]],n[["PN"]])
  ts <- .be_test(d[,"TC"],d[,"TN"],n[["TC"]],n[["TN"]])
  greater <- function(A,B) {
    total <- d[,A]+d[,B]
    stats::phyper(d[,A]-1,total,n[[A]]+n[[B]]-total,n[[A]],lower.tail=FALSE)
  }
  p_TC_highest <- pmax(ts$f1,greater("TC","PC"),greater("TC","PN"))
  p3 <- cbind(tissue=ts$f1, plasma=ps$f1, shared=pmax(ts$f1,ps$f1))
  adj <- function(z) stats::p.adjust(z,method=fdr_method)
  q3 <- matrix(adj(as.vector(p3)),nrow=m,ncol=3L,dimnames=dimnames(p3))
  tol <- 16*.Machine$double.eps
  gate_p <- dp >= min_delta-tol
  gate_t <- dt >= min_delta-tol
  eligible <- pc>0.50 & pn<0.30 & gate_p
  elig_t <- tc>0.50 & tn<0.30 & gate_t
  sig <- q3<alpha
  candidates <- sig & cbind(tissue=gate_t,plasma=gate_p,shared=gate_t & gate_p)
  q <- cbind(Pearson_2_m=adj(ps$chi), Fisher_2_m=adj(ps$f2),
             Fisher_1_m=adj(ps$f1), Fisher_1_3m=q3[,"plasma"])
  up <- (q<alpha) & (dp>0)
  hits <- up & eligible
  ev <- hits[,"Fisher_1_3m"]
  plasma_path <- do.call(paste0,lapply(seq_len(ncol(hits)),function(j) ifelse(hits[,j],"Y","N")))
  concordance <- function(h1,h2) {
    c(both=sum(h1 & h2),first_only=sum(h1 & !h2),
      second_only=sum(!h1 & h2),neither=sum(!h1 & !h2))
  }
  overlap <- rbind(Pearson2_vs_Fisher2=concordance(hits[,1],hits[,2]),
                   Fisher2_vs_Fisher1=concordance(hits[,2],hits[,3]),
                   Fisher1_m_vs_3m=concordance(hits[,3],hits[,4]),
                   Pearson2_vs_EV=concordance(hits[,1],hits[,4]))
  summary <- data.frame(method=colnames(q), n_tested_proteins=m,
                        n_hypotheses_BH=c(m,m,m,3L*m), n_positive_BH=colSums(up),
                        n_candidates=colSums(hits),
                        n_candidates_expected_lt5=colSums(hits & (ps$expected<5)),
                        row.names=NULL)
  if (fdr_method=="BY") names(summary) <- sub("_BH$","_BY",names(summary))

  join <- function(p,t) cbind(plasma=p,tissue=t,shared=p & t)
  qb_p <- stats::p.adjust(ps$chi,method="BH")
  qb_t <- stats::p.adjust(ts$chi,method="BH")
  qt_pearson <- adj(ts$chi)
  bind_up <- join(q[,"Pearson_2_m"]<alpha & dp>0,qt_pearson<alpha & dt>0)
  ev_up <- cbind(plasma=sig[,"plasma"] & dp>0, tissue=sig[,"tissue"] & dt>0,
                 shared=sig[,"shared"] & dp>0 & dt>0)
  gates <- join(eligible,elig_t)
  bind_fc_up <- join(qb_p<alpha & dp>0 & !is.na(ps$logfc) & ps$logfc>log2(bind_fc),
                     qb_t<alpha & dt>0 & !is.na(ts$logfc) & ts$logfc>log2(bind_fc))
  ev_core <- candidates[,c("plasma","tissue","shared"),drop=FALSE]
  rules <- list(common_filter=list(BIND=bind_up & gates, EV=ev_up & gates),
                method_rule=list(BIND=bind_fc_up, EV=ev_core),
                significant_up=list(BIND=bind_up, EV=ev_up))
  labels <- function(x,y) ifelse(x,ifelse(y,"both","BIND_only"),ifelse(y,"BIND_EV_only","neither"))
  comparisons <- list()
  diffrows <- list()
  status <- list()
  for (rule in names(rules)) for (target in c("plasma","tissue","shared")) {
    lhs <- rules[[rule]]$BIND[,target]
    rhs <- rules[[rule]]$EV[,target]
    group <- labels(lhs,rhs)
    key <- paste(rule,target,sep="_")
    status[[key]] <- group
    union_n <- sum(lhs|rhs)
    comparisons[[key]] <- data.frame(rule=rule,target=target,BIND=sum(lhs),BIND_EV=sum(rhs),
      both=sum(lhs & rhs),BIND_only=sum(lhs & !rhs),BIND_EV_only=sum(!lhs & rhs),
      neither=m-union_n,net_EV=sum(rhs)-sum(lhs),Jaccard=if(union_n) sum(lhs & rhs)/union_n else NA_real_)
    keep <- which(lhs!=rhs)
    diffrows[[key]] <- data.frame(rule=rep(rule,length(keep)),target=rep(target,length(keep)),
      protein_id=ids[keep],selected_by=group[keep],delta_plasma=dp[keep],delta_tissue=dt[keep],
      q_BIND_plasma=if(rule=="method_rule") qb_p[keep] else q[keep,"Pearson_2_m"],
      q_BIND_tissue=if(rule=="method_rule") qb_t[keep] else qt_pearson[keep],
      q_EV_target=q3[keep,target],log2FC_PC_PN=ps$logfc[keep],log2FC_TC_TN=ts$logfc[keep],
      plasma_path=if(key=="common_filter_plasma") plasma_path[keep] else rep(NA_character_,length(keep)),
      row.names=NULL)
  }
  comparison <- do.call(rbind,comparisons); rownames(comparison) <- NULL
  differences <- do.call(rbind,diffrows); rownames(differences) <- NULL
  stopifnot(identical(as.logical(ev),as.logical(rules$common_filter$EV[,"plasma"])),
            all(comparison$both + comparison$BIND_only + comparison$BIND_EV_only + comparison$neither==m))
  null <- .bind_ev_null(d[,"PC"]+d[,"PN"],n[["PC"]],n[["PN"]],alpha)
  checks <- NULL
  if (!is.null(reference)) {
    expected <- list(rate_PC=pc,rate_PN=pn,rate_TC=tc,rate_TN=tn,delta_plasma=dp,delta_tissue=dt)
    for (k in colnames(p3)) {
      expected[[paste0("p_",k)]] <- p3[,k]
      expected[[paste0("FDR_",k)]] <- q3[,k]
      expected[[paste0("sig_",k)]] <- sig[,k]
      expected[[paste0("candidate_",k)]] <- candidates[,k]
    }
    expected$p_TC_highest <- p_TC_highest
    expected$FDR_TC_highest <- rep(NA_real_,m)
    expected$sig_TC_highest <- expected$candidate_TC_specific <- rep(FALSE,m)
    checks <- .be_validate(reference,ids,expected,n,alpha,min_delta,fdr_method)
  }
  all_proteins <- data.frame(protein_id=ids,detected_PC=d[,"PC"],n_PC=n[["PC"]],
    detected_PN=d[,"PN"],n_PN=n[["PN"]],detected_TC=d[,"TC"],n_TC=n[["TC"]],
    detected_TN=d[,"TN"],n_TN=n[["TN"]],rate_PC=pc,rate_PN=pn,rate_TC=tc,rate_TN=tn,
    delta_tissue=dt,delta_plasma=dp,log2FC_PC_PN=ps$logfc,log2FC_TC_TN=ts$logfc,
    raw_PC=rr[,"PC"],raw_PN=rr[,"PN"],delta_plasma_raw=dp0,gain=dp-dp0,
    NA_plasma=na_p,NA_PC=1-rr[,"PC"],NA_PN=1-rr[,"PN"],
    min_expected=ps$expected,constant_plasma=!ps$varying,
    p_Pearson_2=ps$chi,p_Fisher_2=ps$f2,p_Fisher_1=ps$f1,
    setNames(as.data.frame(q),paste0("q_",colnames(q))),
    p_Pearson_tissue=ts$chi,p_tissue=ts$f1,p_shared=p3[,"shared"],
    q_tissue_3m=q3[,"tissue"],q_shared_3m=q3[,"shared"],
    q_Pearson_tissue_m=qt_pearson,q_BIND_plasma_BH=qb_p,q_BIND_tissue_BH=qb_t,
    p_TC_highest=p_TC_highest,FDR_TC_highest=NA_real_,sig_TC_highest=FALSE,
    candidate_TC_specific=FALSE,eligible=eligible,plasma_path=plasma_path,
    setNames(as.data.frame(hits),paste0("hit_",colnames(hits))),
    setNames(as.data.frame(candidates),paste0("candidate_",colnames(candidates))),
    as.data.frame(status,stringsAsFactors=FALSE),row.names=NULL,stringsAsFactors=FALSE)
  markers <- all_proteins[ev,,drop=FALSE]
  markers <- markers[order(-markers$gain,markers$protein_id,na.last=TRUE),,drop=FALSE]
  out <- list(group_sizes=n,summary=summary,overlap=overlap,markers=markers,all=all_proteins,
    checks=checks,null_check=null$summary,null_by_margin=null$detail,alpha=alpha,min_delta=min_delta,
    comparison=comparison,differences=differences,bind_fc=bind_fc,fdr_method=fdr_method,
    main_family_size=3L*m,has_raw=has_raw)
  out$readout <- .be_readout(out)
  if (!is.null(out_dir)) .be_write(out,out_dir)
  out
}

.be_validate <- function(reference,ids,expected,n,alpha,min_delta,fdr_method) {
  .be_id(reference$protein_id,"Reference protein")
  if (!setequal(ids,as.character(reference$protein_id)))
    stop("reference must contain all classified proteins, before filtering.")
  ref <- reference[match(ids,reference$protein_id),,drop=FALSE]
  checks <- data.frame(field=names(expected),mismatches=vapply(names(expected),function(k) {
    if (!k %in% names(ref)) return(NA_integer_)
    z <- ref[[k]]
    v <- expected[[k]]
    if (!is.numeric(z) && !is.logical(z)) return(NA_integer_)
    if (all(is.na(v))) return(sum(!is.na(z)))
    sum(!is.finite(z) | abs(z-v)>1e-10)
  },integer(1)),row.names=NULL)
  s <- attr(reference,"analysis_settings",exact=TRUE)
  if (!is.null(s)) {
    checks <- rbind(checks,data.frame(
      field=c("main_family_size","fdr_method","min_delta","alpha","group_sizes"),
      mismatches=as.integer(!c(isTRUE(s$main_family_size==3L*length(ids)),
         identical(s$fdr_method,fdr_method),isTRUE(all.equal(s$min_delta,min_delta)),
         isTRUE(all.equal(s$alpha,alpha)),isTRUE(all(s$group_sizes[names(n)]==n)) &&
           length(s$group_sizes)==4L))))
  }
  if (anyNA(checks$mismatches) || any(checks$mismatches>0,na.rm=TRUE))
    warning("Reference differs or is incomplete. Review $checks before using these independently computed results.",call.=FALSE)
  checks
}

# 在零假设下固定 PC、PN 样本量和合计检出数。统计未经多重校正、未加效应门槛的拒绝概率。
# 汇总时按具有相同边际的蛋白数加权。常量表不参与该诊断，但仍计入主检验族。
.bind_ev_null <- function(totals,u,v,alpha) {
  N <- u+v
  k <- sort(unique(totals[totals>0 & totals<N]))
  sizes <- t(vapply(k,function(h) {
    j <- seq.int(max(0,h-v),min(u,h))
    mass <- stats::dhyper(j,h,N-h,u)
    mass <- mass/sum(mass)
    mu <- h/N
    z2 <- (j/u-(h-j)/v)^2/(mu*(1-mu)*(1/u+1/v))
    pp <- stats::pchisq(z2,df=1,lower.tail=FALSE)
    sorted <- sort(mass)
    pf <- cumsum(sorted)[findInterval(mass*(1+1e-7), sorted)]
    po <- stats::phyper(j-1,h,N-h,u,lower.tail=FALSE)
    c(Pearson_2=sum(mass[pp<alpha]),Fisher_2=sum(mass[pf<alpha]),Fisher_1=sum(mass[po<alpha]))
  },c(Pearson_2=0,Fisher_2=0,Fisher_1=0)))
  detail <- data.frame(total_detected=k,proteins=tabulate(match(totals,k),nbins=length(k)),
                       min_expected=min(u,v)*pmin(k,N-k)/N,sizes,row.names=NULL)
  summarize <- function(label,take) {
    sub <- detail[take,,drop=FALSE]
    w <- sub$proteins
    avg <- function(z) if(length(w)) stats::weighted.mean(z,w) else NA_real_
    data.frame(stratum=label,proteins=sum(w),nominal_alpha=alpha,
        mean_type1_Pearson_2=avg(sub$Pearson_2),mean_type1_Fisher_2=avg(sub$Fisher_2),
        mean_type1_Fisher_1=avg(sub$Fisher_1),
        n_Pearson_above_alpha=sum(w[sub$Pearson_2>alpha+1e-12]),
        n_Fisher_above_alpha=sum(w[sub$Fisher_2>alpha+1e-12]),
        n_Fisher1_above_alpha=sum(w[sub$Fisher_1>alpha+1e-12]))
  }
  summary <- rbind(summarize("varying_all",rep(TRUE,length(k))),
                   summarize("min_expected_lt5",detail$min_expected<5),
                   summarize("min_expected_ge5",detail$min_expected>=5))
  list(summary=summary,detail=detail)
}

.be_ref_state <- function(b) {
  if(is.null(b$checks)) return("none")
  if(anyNA(b$checks$mismatches) || any(b$checks$mismatches!=0)) return("review")
  "ok"
}
