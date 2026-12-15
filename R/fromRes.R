### called by different functions like getResults(), plotICC(),
### transformToBista() or equat1pl()

### called by getRestuls() and plotICC() ---------------------------------------

eapFromRes <- function ( resultsObj, idVarName = NULL, verbose = TRUE ) {
   checkmate::assert_character(idVarName, null.ok = TRUE, len = 1)
   eapRo<- setdiff(intersect( which(resultsObj[,"par"] == "eap"),which(resultsObj[,"indicator.group"] == "persons")), which(resultsObj[,"derived.par"] == "rel"))
   id   <- unique(resultsObj[intersect(which(resultsObj[,"type"] == "tech"), which(resultsObj[,"par"] == "ID")),"derived.par"])
   id   <- getIdVarName(id, idVarName, verbose=verbose)
   if(length(eapRo) == 0) {
      warning("'resultsObj' does not contain any eap values.")
      return ( NULL )
   } else {
      sel  <- resultsObj[eapRo,]
      sel  <- do.call("rbind", by(sel, INDICES = sel[,c("model", "group")], FUN = function ( gr ) {
              res  <- reshape2::dcast ( gr , model+group+var1~derived.par, value.var = "value")
              colnames(res)[-c(1:2)] <- c(id, "EAP", "SE.EAP")[c(1:(ncol(res)-2))]
              weg  <- match(c("model", id), colnames(res))
              res  <- data.frame ( res[,c("model", id)], dimension = as.character(gr[1,"group"]), res[,-weg,drop=FALSE], stringsAsFactors = FALSE)
              return(res)}))
      return(sel)
   }  }


### called by getRestuls() and plotICC() ---------------------------------------

wleFromRes <- function(resultsObj, idVarName = NULL, verbose=TRUE) {
  checkmate::assert_character(idVarName, null.ok = TRUE, len = 1)
  checkmate::assert_logical(verbose, len = 1)
  #
  wleRo <- setdiff(intersect(which(resultsObj[,"par"] %in% c("wle","NitemsSolved", "NitemsTotal")),
                             which(resultsObj[,"indicator.group"] == "persons")),
                   which(resultsObj[,"derived.par"] == "rel"))
  if(length(wleRo) == 0){
    warning("'resultsObj' does not contain any WLE values.")
    return(NULL)
  }  else  {
    sel  <- resultsObj[wleRo,]
    sel  <- do.call("rbind", by(sel, INDICES = sel[,c("model", "group")], FUN = function ( gr ) {
      res  <- reshape2::dcast ( gr , model+var1~par+derived.par, value.var = "value")
      id   <- resultsObj[intersect(intersect(which(resultsObj[,"model"] == gr[1,"model"]),which(resultsObj[,"type"] == "tech")), which(resultsObj[,"par"] == "ID")),"derived.par"]
      id   <- getIdVarName(id, idVarName, verbose=verbose)
      recSt<- paste("'var1'='",id,"'; 'NitemsSolved_NA'='NitemsSolved'; 'NitemsTotal_NA'='NitemsTotal'",sep="")
      colnames(res) <- car::recode ( colnames(res) , recSt)
      weg  <- match(c("model", id), colnames(res))
      res  <- data.frame ( res[,c("model", id),], dimension = as.character(gr[1,"group"]), res[,-weg,drop=FALSE], stringsAsFactors = FALSE)
      return(res)}))
    return(sel)
  }  }

### called by getRestuls(), transformToBista() and plotICC() -------------------

pvFromRes <- function(resultsObj, toWideFormat = TRUE, idVarName = NULL, verbose=TRUE) {
  checkmate::assert_character(idVarName, null.ok = TRUE, len = 1)
  lapply(c(toWideFormat, verbose), checkmate::assert_logical, len = 1)
  #
  pvRow <- intersect(which(resultsObj[,"par"] == "pv"),
                     which(resultsObj[,"indicator.group"] == "persons"))
  if(length(pvRow) == 0){
    warning("'resultsObj' does not contain any pv values.")
    return(NULL)
  }  else  {
    sel  <- resultsObj[pvRow, ]
    id   <- unique(resultsObj[intersect(which(resultsObj[,"type"] == "tech"),
                                        which(resultsObj[,"par"] == "ID")),"derived.par"])
    id   <- getIdVarName(id, idVarName, verbose=verbose)
    if (toWideFormat == TRUE ) {
      sel  <- do.call("rbind", by(sel, INDICES = sel[,c("model","group")], FUN = function(gr){
        res  <- reshape2::dcast(gr, model+var1~derived.par, value.var = "value")
        colnames(res)[2] <- id
        weg  <- match(c("model", id), colnames(res))
        res  <- data.frame(res[,c("model", id)], dimension = as.character(gr[1,"group"]),
                           res[,-weg,drop=FALSE], stringsAsFactors = FALSE)
        return(res)}))
    }  else  {
      sel  <- sel[,c("model", "var1", "group", "derived.par", "value")]
      recSt<- paste ( "'var1'='",id,"'; 'derived.par'='imp'",sep="")
      colnames(sel) <- car::recode ( colnames(sel), recSt)
    }
    return(sel)
  }  }

### fuer pcm model mit dif und in tam gerechnet
itemFromResPcmDifTam <- function(sel, pval, adb, sdb) {
   ind1 <- intersect(which(sel[,"par"] == "est"), grep("Cat", sel[,"var2"]))
   sel[ind1,"var2"] <- paste0("Cat", as.numeric(eatTools::removeNonNumeric(sel[ind1,"var2"]))+1)
   qmat <- unique(subset(sel, par == "Nvalid")[,"var1", drop=FALSE])
   rows <- findItemRows(qMatrix=qmat, dataFrame=sel, colQ = "var1", colDF = "var1")
   sel  <- data.frame(sel, eatTools::halveString(sel[,"var1"], "_", first=TRUE, colnames = c("item", "dif")), stringsAsFactors = FALSE)
   sel[which(is.na(sel[,"var2"] )),"var2"] <- "Cat1"
   selW <- tidyr::pivot_wider(sel[rows,-eatTools::whereAre(c("var1", "source", "type", "indicator.group", "group", "model"), colnames(sel), verbose=FALSE)],  id_cols = c("item", "var2"), names_from = c("dif", "par", "derived.par"), values_from ="value") |> eatTools::makeDataFrame(verbose=FALSE)
   colnames(selW) <- car::recode(colnames(selW), "'var2'='category'; 'NA_est_NA'='est'; 'X_DIF_sex_0_est_NA'='estDif'; 'NA_est_se'='se'; 'X_DIF_sex_0_est_se'='seDif'; 'NA_itemP_NA'='itemP'; 'NA_Nvalid_NA'='Nvalid'; 'NA_itemDiscrim_NA'='itemDiscrim'")
   selW[,"absDif"]<- 2*abs(selW[,"estDif"])
   selW[,paste("CI__", pval ,"__lb",sep="")] <- selW[,"absDif"] - 2*abs(qnorm(0.5*(1-pval))) * selW[,"seDif"]
   selW[,paste("CI__", pval ,"__ub",sep="")] <- selW[,"absDif"] + 2*abs(qnorm(0.5*(1-pval))) * selW[,"seDif"]
   selW<- lord1980(dat=selW, absDifCol="absDif", seDifCol="seDif", lbCol=paste("CI__",pval,"__lb",sep=""), ubCol=paste("CI__",pval,"__ub",sep=""), adb=adb, sdb=sdb)
   return(selW)}

### called by getRestuls(), equat1pl(), transformToBista() and prepareAndCheckEatModelObject()
### Funktion wird so oft ausgefuehrt, wie es Modelle gibt
itemFromRes <- function ( resultsObj) {
     ### hier muss "rbind.fill" genommen werden, denn 1pl und 2pl Modelle unterscheiden sich in den Spalten (bei 2pl gibt es zusaetzliche Diskriminationsspalten)
          res <- Filter(Negate(is.null), by ( data = resultsObj, INDICES =resultsObj[,"model"], FUN = function ( mod ) {
                 sel  <- mod[intersect( which(mod[,"par"] %in% c("est", "estSlope", "Nvalid", "itemP", "ptBis", "itemDiscrim", "offset")),which(mod[,"indicator.group"] == "items")),]
                 if(nrow(sel)==0) {
                     return(NULL)
                 }
                 isDif<- intersect(which(mod[,"type"] == "tech"), which(mod[,"par"] == "DIF.var"))
                 if(length(isDif)>0) {                                          ### dier hier erzeugten werte braucht man immer, wenn es dif gibt (dichotom und partial credit)
                     pval<- intersect(intersect(which(mod[,"type"] == "tech"), which(mod[,"par"] == "dif")), which(mod[,"derived.par"] == "p.value"))
                     stopifnot (length(pval) == 1)
                     pval<- mod[pval, "value"]                                  ### untere Zeile: adb = 'abs.dif.bound'; sdb = 'sig.dif.bound'
                     adb <- mod[intersect(intersect(which(mod[,"type"] == "tech"), which(mod[,"par"] == "dif")), which(mod[,"derived.par"] == "abs.dif.bound")),"value"]
                     sdb <- mod[intersect(intersect(which(mod[,"type"] == "tech"), which(mod[,"par"] == "dif")), which(mod[,"derived.par"] == "sig.dif.bound")),"value"]
                 }
     ### ist es partial credit mit dif in tam? dann spezielle Auslesefunktion benutzen             
                 isPC <- length(grep("Cat2", sel[,"var2"])) > 0
                 soft <- unique(sel[,"source"])
                 sel[,"isPC"] <- isPC
                 if(length(isDif)>0 && isPC && soft == "tam")  {
                     sel <- itemFromResPcmDifTam(sel, pval=pval, adb=adb, sdb=sdb)
                 }  else  {
     ### gibt es DIF? wenn ja, wird das separat ausgelesen und drangemergt
                     if(length(isDif) > 0) {                                    ### untere Zeile: alle Variablen auslesen (quasi ein Hilfsobjekt)
                        vars     <- mod[intersect(which(mod[,"type"] == "tech"),which(mod[,"par"] == "variablen")),"derived.par"]
     ### to do: das hier funktioniert noch nicht fuer bspw. example 11 
                        itemList <- do.call("rbind", lapply(vars, FUN = function ( v ) {
                                    ind <- grep(paste0("_",v,"_"), sel[,"var1"])
                                    it  <- sort(unique(sel[ind,"var1"]))
                                    if(length(it)>2) {
                                       warning(paste0("DIF variable '",mod[isDif,"derived.par"],"' seems to have more than two categories. To date, this is not supported by 'eatModel'."))
                                    }
                                    return(data.frame(item = v, dif = it[1], weg = it[length(it)] , stringsAsFactors = FALSE) ) }))
                        weg      <- eatTools::whereAre ( itemList[,"weg"], sel[,"var1"], verbose=FALSE)
                        forDif   <- eatTools::whereAre ( itemList[,"dif"], sel[,"var1"], verbose=FALSE)
                        stopifnot(length( intersect(weg, forDif)) == 0 )
                        selForDif<- sel[forDif, ]
                        sel      <- sel[-c(weg, forDif) , ]
                        sel      <- sel[which ( sel[,"par"] != "ptBis" ) , ]    ### Hotfix: wenn DIF ausgegeben, wird keine ptBis berechnet
                        selDIF   <- reshapeForDIF(selForDif=selForDif, vars=vars, pval=pval, adb=adb, sdb=sdb)
                     }
                     sel  <- do.call(plyr::rbind.fill, by(sel, INDICES = sel[,"group"], FUN = function ( gr ) {
     ### erstmal ohne schulformspezifische p-Werte (die kommen spaeter dazu)
                             for(v in c("var2", "par", "derived.par")) { gr[,v] <- car::recode(gr[,v], "NA=''")}
                             res  <- reshape2::dcast ( unique(gr), model+var1~var2+par+derived.par, value.var = "value") |> dplyr::mutate(dimension= as.character(gr[1,"group"]))
                             colnames(res) <- eatTools::crop(colnames(res), char = "_") |> car::recode(recodes = "'var1'='item'; 'est_infit'='infit'; 'est_outfit'='outfit'; 'estSlope_se'='seSlope'; 'estSlope_NA'='estSlope'; 'offset_NA'='estOffset'; 'ptBis_NA'='ptBis'") |> stringr::str_replace_all(pattern ="est_se", replacement = "se") |> stringr::str_replace_all(pattern ="est_NA", replacement = "est") |> eatTools::crop(char="NA") |> eatTools::crop(char="_")
     ### wenn es nur Cat1 in den Spaltennamen gibt, es also Rasch/2pl ist, soll Cat1 rausgeloescht werden
                             if(length(grep("Cat2", colnames(res)))==0) {res <- adaptOutputForNonPCM(res)}
                             return(res)}))
                     if(length(isDif) > 0 && isPC == TRUE && soft %in% c("conquest", "conquest5")) {
                        sel <- selDIF 
                     } else {
                        if(length(isDif) > 0) {
                           ciCo<- colnames(selDIF)[grep("^CI__", colnames(selDIF))]
                           sel <- merge(sel, selDIF[,c("item", "model", "estDif", "seDif", "infitDif", "absDif", ciCo, "difIndex", "ETS")], by=c("item","model"), all=TRUE)
                        }
                     }
                     return(sel)
                 }
          }))
     ### simplify and reshape (aber nur das, was PCM ist) ... die alte Funktion endete hier
          res <- simplifyAndReshape(res=res)
          return(res)}

simplifyAndReshape <- function(res){
          ispc<- sapply(res, FUN = function(x) {length(grep("^Cat2", colnames(x)))>0})
          if(any(ispc)) {                                                       ### das soll nur fuer partial credit stattfinden, aber nicht fuer pcm + dif + tam, das wird schon vorher abgefangen (hoffe ich)
             ind1<- which(ispc)
             res <- do.call(plyr::rbind.fill, lapply(ind1, FUN = function(ii) {res[[ii]]}))
             cols<- grep("^Cat", colnames(res), value=TRUE, ignore.case=TRUE)
             resL<- reshape2::melt(res, measure.vars = cols, na.rm=TRUE) |> tidyr::separate(col = "variable", into = c("category", "parameter", "crit")) |> suppressWarnings()
             ind2<- which(resL[,"crit"] == "thurstone")
             if(length(ind2)>0) {resL[ind2,"parameter"] <- ""}
             res <- reshape2::dcast(resL, ... ~ parameter+crit, value.var = "value")
             colnames(res ) <- eatTools::crop(eatTools::crop(colnames(res), "NA"), "_")
             if(!all(ispc)) {
                res2<- do.call(plyr::rbind.fill, lapply(setdiff(1:length(ispc), ind1), FUN = function(ii) {res[[ii]]}))
                res <- plyr::rbind.fill(res, res2)
             }
          } else {
             res <- do.call(plyr::rbind.fill, res)
          }
          return(res)}

reshapeForDIF <- function(selForDif, vars, pval, adb, sdb) {
          selDIF <- do.call("rbind", by(selForDif, INDICES = selForDif[,"group"], FUN = function ( gr ) {
                    res  <- reshape2::dcast ( gr , model+var1~par+derived.par, value.var = "value")
                    mat  <- lapply( vars, FUN = function ( v ) { grep(paste0("_",v,"_"), res[,"var1"])})
                    stopifnot (  all ( sapply(mat, length) == 1) )
                    res[unlist(mat),"item"]  <- vars
                    colnames(res) <- car::recode ( colnames(res) , "'est_infit'='infitDif'; 'est_se'='seDif'; 'est_NA'='estDif'")
                    res[,"absDif"]<- abs(res[,"estDif"] * 2 )
                    res[,paste("CI__", pval ,"__lb",sep="")] <- res[,"absDif"] - 2*abs(qnorm(0.5*(1-pval))) * res[,"seDif"]
                    res[,paste("CI__", pval ,"__ub",sep="")] <- res[,"absDif"] + 2*abs(qnorm(0.5*(1-pval))) * res[,"seDif"]
                    res  <- lord1980(dat=res, absDifCol="absDif", seDifCol="seDif", lbCol=paste("CI__",pval,"__lb",sep=""), ubCol=paste("CI__",pval,"__ub",sep=""), adb=adb, sdb=sdb)
                    return(res)}))
          return(selDIF)}

adaptOutputForNonPCM <- function(res){
       newNam <- eatTools::crop(eatTools::removePattern(colnames(res), "Cat1"), char="_") |> car::recode(recodes = "'offset'='estOffset'")
       if(length(newNam) != length(unique(newNam))) {
          colnames(res) <- make.unique(newNam, sep="___")
          resL <- reshape2::melt(res, id.vars = c("model", "item", "dimension"), na.rm=TRUE)
          resL[,"variable"] <- eatTools::halveString(as.character(resL[,"variable"]), "___")[,1]
          res  <- reshape2::dcast(resL, model + item + dimension~...,value.var = "value")
       } else {
          colnames(res) <- newNam
       }
       return(res)}

compatibility1 <- function (dat, name) {
             if(name %in% colnames(dat)) {
                var2 <- dat[,name]
             } else {
                var2 <- "Cat1"
             }
             return(var2)}

### called by getRestuls() and addQ3() -----------------------------------------

q3FromRes <- function(resultsObj, out = c("wide", "long"), triangular = FALSE){
  out <- match.arg(out, choices = c("wide", "long"))
  checkmate::assert_logical(triangular, len = 1)
  #
  out   <- match.arg(arg = out, choices = c("wide", "long" ))
  selM  <- by(data = resultsObj, INDICES = resultsObj[,"model"], FUN = function(mr){
    sel  <- mr[which(mr[,"par"] == "q3"),]
    if ( nrow(sel)>0) {
      if ( out == "wide") {
        sel  <- reshape2::dcast( sel, var1~var2, value.var = "value")
        if (triangular ) {sel <- eatTools::makeTria(sel)}
      }  else  {
        sel  <- sel[,c("var1", "var2", "value")]
      }
    } else  { sel <- NULL }
    return(sel)})
  return(selM)}

### called by transformToBista() and other fromRes-functions  ------------------

getIdVarName <- function ( id, idVarName, verbose=TRUE) {
          if (length( id ) == 0 ) {
              if(is.null(idVarName)) {
                 new <- "idstud"
                 add <- " You can use the 'idVarName' argument to define the preferred name for id."
              } else { 
                 new <- idVarName
                 add <- ""
              }
              if(verbose){cli::cli_warn(c("Cannot identify student identifier variable. Possible reasons:", "x"="'resultsObj' was created by an older version of 'eatModel'", "x"="'mirt' was used.", "i" = paste0("Solution: student id variable will be defaulted to '",new,"'.",add)))}
              id <- new
          }
          return(id)}



### not called  ----------------------------------------------------------------

regcoefFromRes <- function (resultsObj, digits = NULL){
  checkmate::assert_numeric(digits, len = 1, null.ok = TRUE)
  #
  regRo<- which(resultsObj[,"type"] == "regcoef")
  if(length(regRo)==0) {
    cat("No regression coefficients found in results object.\n")
    return(NULL)
  }  else  {
    re <- resultsObj[regRo,]
    re <- by(re, INDICES = re[,c("model", "group")], FUN = function (m) {
      m[,"derived.par"] <- car::recode(m[,"derived.par"], "NA='est'")
      mw <- reshape2::dcast(m, var1~derived.par, value.var="value")
      mw[,"p"]   <- 2*(1-pnorm(abs(mw[,"est"] / mw[,"se"])))
      mw[,"sig"] <- eatTools::num.to.cat(mw[,"p"], cut.points = c(0.001, 0.01, 0.05, 0.1),
                                         cat.values = c("***", "**", "*", ".", ""))
      colnames(mw)[1] <- "parameter"
      if(!is.null(digits)) {mw <- eatTools::roundDF(mw, digits =digits)}
      return(mw)}, simplify=FALSE)
    nam<- eatTools::facToChar(expand.grid(attr(re, "dimnames")[["model"]],
                                          attr(re, "dimnames")[["group"]]))
    names(re) <- paste0("model: '",nam[,1],"', group: '",nam[,2],"'")
    re <- re[lengths(re) != 0]
    return(re)
  }}

### not called  ----------------------------------------------------------------

correlationFromRes <- function(resultsObj, digits = NULL){
  checkmate::assert_numeric(digits, len = 1, null.ok = TRUE)
  #
  corRo<- which(resultsObj[,"par"] == "correlation")
  if(length(corRo)==0) {
    cat("No correlation coefficients found in results object.\n")
    return(NULL)
  }  else  {
    re <- resultsObj[corRo,]
    re <- by(re, INDICES = re[,"model"], FUN = function (m) {
      mw <- reshape2::dcast(m, var1~var2, value.var="value")
      if(!is.null(digits)) {mw <- eatTools::roundDF(mw, digits =digits)}
      return(mw)}, simplify=FALSE)
    return(re)
  }}

### not called  ----------------------------------------------------------------

wleRelFromRes <- function(resultsObj){
  ret <- resultsObj[intersect(which(resultsObj[,"derived.par"] == "rel"),
                              which(resultsObj[,"par"] == "wle")),
                    c("model", "group", "value")]
  colnames(ret) <- car::recode(colnames(ret), "'value'='rel'; 'group'='domain'")
  return(ret)}

### not called  ----------------------------------------------------------------

eapRelFromRes <- function(resultsObj){
  ret <- resultsObj[intersect(which(resultsObj[,"derived.par"] == "rel"),
                              which(resultsObj[,"par"] == "eap")),
                    c("model", "group", "value")]
  colnames(ret) <- car::recode(colnames(ret), "'value'='rel'; 'group'='domain'")
  return(ret)}

# reichert den data.frame mit spalten fuer dif indices an
# lbCol = lower bound column; ubCol = upper bound column; adb = 'abs.dif.bound'; sdb = 'sig.dif.bound'
lord1980 <- function(dat, absDifCol, seDifCol, lbCol, ubCol, adb=NULL, sdb=NULL) {
       allV <- list(absDifCol=absDifCol, seDifCol=seDifCol, lbCol=lbCol, ubCol=ubCol)
       allN <- lapply(allV, FUN=function(ii) {eatTools::existsBackgroundVariables(dat = dat, variable=ii)})
       ret  <- data.frame ( dat, do.call("rbind", apply(dat[,c(allN[["absDifCol"]], allN[["seDifCol"]], allN[["lbCol"]], allN[["ubCol"]])], MARGIN = 1, FUN = function ( d ) {
               check <- all(!is.na(d))
               if(check == TRUE) {
                  if(!is.null(adb) && !is.null(sdb)) {
                     crit1 <- d[[allN[["absDifCol"]]]] > adb
                     crit2 <- !all ( sort ( c ( d[[allN[["lbCol"]]]], sdb , d[[allN[["ubCol"]]]]), index.return = TRUE)$ix == 1:3 )
                     if ( crit1 == TRUE & crit2 == TRUE) { res <- 1 }  else { res <- 0}
                  } else {
                     res <- NA
                  }
     ### Implementiere Formel nach Lord (1980) und ETS-Klassifikation von DIF; siehe Funktion equating.rasch aus 'eatRest'
                  ets   <- "A"
                  ets1  <- d[[allN[["absDifCol"]]]] > 0.43
                  ets2  <- !all ( sort ( c ( d[[allN[["lbCol"]]]], 0 , d[[allN[["ubCol"]]]]), index.return = TRUE)$ix == 1:3 )
                  if(ets1 == TRUE & ets2 == TRUE) { ets <- "B" }
                  etsC1 <- d[[allN[["absDifCol"]]]] > 0.64
                  etsC2 <- !all(sort ( c ( d[[allN[["lbCol"]]]], 0.43 , d[[allN[["ubCol"]]]]), index.return = TRUE)$ix == 1:3 )
                  if(etsC1 == TRUE & etsC2 == TRUE) { ets <- "C" }
                  res   <- data.frame(difIndex = res, ETS = ets )
               } else {
                  res   <- data.frame(difIndex = NA, ETS = NA )
               }
               return(res)})))
       return(ret)}        
