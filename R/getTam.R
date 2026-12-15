### getTamResult() is called by getResults()
### the other functions are called by getTamResult()

getTamResults <- function(runModelObj, omitFit, omitRegr, omitWle, omitPV, nplausible , ntheta , normal.approx, samp.regr, theta.model, np.adj, Q3, q3MinObs, q3MinType,
                     pvMethod , group, beta_groups , level , n.iter , n.burnin, adj_MH , adj_change_MH , refresh_MH, accrate_bound_MH,	sample_integers, theta_init, print_iter , verbose, calc_ic, seed) {
         qMatrix<- attr(runModelObj, "defineModelObj")[["qMatrix"]]
         qL     <- eatTools::facToChar(reshape2::melt(qMatrix, id.vars = colnames(qMatrix)[1], variable.name = "dimensionName", na.rm=TRUE))
         qL     <- qL[which(qL[,"value"] != 0 ) , ]
         varName<- colnames(qMatrix)[1]                                         ### untere Zeile: Standardfehler auslesen, falls vorhanden
         if( omitRegr == FALSE && !inherits(runModelObj, "tamBayes")) {
             beg <- Sys.time()
             txt <- capture.output (regr <- tam.se(runModelObj))                ### Namen der Regressoren stehen nicht im tam-Output 'reg' drin, nur Ziffern
             diffe <- Sys.time() - beg
             if(as.numeric(diffe) > 0.2) {message(paste0("Model '",attr(runModelObj, "defineModelObj")[["analysis.name"]], "': Getting standard errors with the tam.se function: ", eatTools::timeFormat(diffe)))}
             stopifnot ( nrow(regr$beta) == ncol(attr(runModelObj, "Y") )+1)    ### die Namen muessen daher jetzt wieder aus den Spaltennamen der Y-Matrix rekonstruiert werden
             rownames(regr$beta) <- c("(Intercept)", colnames(attr(runModelObj, "Y")))
         } else {
             regr <- NULL
         }
    ### wenn PVs bayesianisch gezogen werden sollen ohne dass 'tam.mml' aufgerufen wurde, muessen alle Schritte bis zur PV-Ziehung nun uebersprungen werden
         if ( !inherits(runModelObj, "tamBayes") ) {leseAlles <- TRUE} else {leseAlles <- FALSE}
         ret    <- NULL                                                         ### Rueckgabeobjekt initialisieren, und untere Zeile: Itemparameter auslesen
         resItem<- getTamItempars(runModelObj=runModelObj, qL=qL, qMatrix=qMatrix, leseAlles = leseAlles)
         ret    <- rbind(ret, resItem[["shw1"]], resItem[["shw2"]], resItem[["shw3"]])
    ### deskriptive Werte auslesen
         ret    <- rbind(ret, getTamDescriptives(runModelObj=runModelObj, qL=qL, qMatrix=qMatrix, leseAlles = leseAlles, software = "tam"))
    ### Diskriminationswerte auslesen
         ret    <- rbind(ret, getTamDiscrim(runModelObj=runModelObj, qL=qL, qMatrix = qMatrix, leseAlles = leseAlles, software="tam"))
    ### 2pl- und gpcm-Diskriminationsparameter auslesen
         ret    <- rbind(ret, getTam2plDiscrim(runModelObj=runModelObj, qMatrix=qMatrix, leseAlles = leseAlles, regr = regr, omitRegr=omitRegr))
    ### Infit auslesen
         beg    <- Sys.time()
         if(inherits(try(ret <- rbind(ret, getTamInfit(runModelObj=runModelObj, qL=qL, qMatrix = qMatrix, leseAlles = leseAlles, omitFit = omitFit, seed=seed)), silent=TRUE ),"try-error"))  {
            cli::cli_warn(c("Error in the computation of infit values with 'tam.fit'. Possible reasons:", "x"="DIF estimation in partial credit models using TAM", "x"=paste0("irtmodel = '",attr(runModelObj, "defineModelObj")[["irtmodel"]],"' was used even though the data are dichotomous."), "i" = "Solution: Infit estimation is skipped."))
         } else {
            diffe <- Sys.time() - beg
            if(as.numeric(diffe) > 0.2) {message(paste0("Model '",attr(runModelObj, "defineModelObj")[["analysis.name"]], "': Getting infit parameters calling tam.fit from getTamInfit: ", eatTools::timeFormat(diffe)))}
         }
    ### Populationsparameter auslesen
         ret    <- rbind(ret, getTamPopPar(runModelObj=runModelObj, qMatrix=qMatrix, leseAlles = leseAlles))
    ### Regressionsparameter auslesen
         ret    <- rbind(ret, getTamRegPar(runModelObj=runModelObj, qMatrix=qMatrix, leseAlles = leseAlles, omitRegr = omitRegr, regr=regr))
    ### Modellindizes auslesen
         ret    <- rbind(ret, getTamModInd(runModelObj=runModelObj, leseAlles = leseAlles))
    ### Personenparameter auslesen (WLEs)
         beg    <- Sys.time()
         ret    <- rbind(ret, getTamWles(runModelObj=runModelObj, qMatrix=qMatrix, leseAlles = leseAlles, omitWle = omitWle))
         diffe <- Sys.time() - beg
         if(as.numeric(diffe) > 0.2) {message(paste0("Model '",attr(runModelObj, "defineModelObj")[["analysis.name"]], "': Getting WLEs calling tam.wle from getTamWles: ", eatTools::timeFormat(diffe)))}
    ### PVs auslesen
         beg    <- Sys.time()
         tamArg <- as.list(match.call(definition = getTamResults))
         weg    <- which(names(tamArg) %in% c("tamobj", "Y", "runModelObj", "qMatrix", "leseAlles", "omitPV", "pvMethod", "omitFit", "omitRegr", "omitWle"))
         if ( length(weg)>0) {tamArg <- tamArg[-weg]}
         # tamArg <- lapply ( tamArg[2:length(tamArg)], eval )                  ### das klappt irgendwie nicht, also in den folgenden
         tamarg <- list()                                                       ### vier Zeilen auf die komplizierte Variante
         for ( i in 2:length(tamArg)) {
              tamarg[[names(tamArg)[i]]] <- eval(tamArg[[i]])
         }
         retPVs <- getTamPVs ( runModelObj=runModelObj, qMatrix=qMatrix, leseAlles = leseAlles, omitPV = omitPV, pvMethod = pvMethod, tam.pv.arguments = tamarg)
         ret    <- rbind(ret, retPVs)
         diffe <- Sys.time() - beg
         if(as.numeric(diffe) > 0.2) {message(paste0("Model '",attr(runModelObj, "defineModelObj")[["analysis.name"]], "': Getting PVs calling tam.pv from getTamPVs: ", eatTools::timeFormat(diffe)))}
    ### EAPs auslesen
         ret    <- rbind(ret, getTamEAPs(runModelObj=runModelObj, qMatrix=qMatrix, leseAlles = leseAlles))
    ### Q3 auslesen
         beg    <- Sys.time()
         ret    <- rbind(ret, getTamQ3(runModelObj=runModelObj, leseAlles = leseAlles, shw1 = resItem[["shw1"]], Q3=Q3, q3MinObs=q3MinObs, q3MinType=q3MinType))
         diffe  <- Sys.time() - beg
         if(as.numeric(diffe) > 0.2) {message(paste0("Model '",attr(runModelObj, "defineModelObj")[["analysis.name"]], "': Getting Q3 statistic calling tam.modelfit from getTamQ3: ", eatTools::timeFormat(diffe)))}
         return(ret)}

### ----------------------------------------------------------------------------

### funktion fuer die kombination aus DIF und partial credit
getTamItemparsDIF_PC <- function(runModelObj, qL, qMatrix) {
         dat <- data.frame ( isItem=FALSE, item = rownames(runModelObj[["xsi"]]), runModelObj[["xsi"]], stringsAsFactors = FALSE)
         ind <- findItemRows(qMatrix, dataFrame=dat, colQ = "item", colDF = "item", index2 = "step")
         dat[ind,"isItem"] <- TRUE
         for(i in ind) {
             i4 <- gregexpr(pattern = ":", text = dat[i,"item"])[[1]]
             if(i4 == -1) {
                dat[i,"item"] <- paste0(dat[i,"item"], ":step0")
             } else {
                dat[i,"item"] <- paste0(substr(dat[i,"item"],1,i4), "step0:", substring(dat[i,"item"],i4+1))
             }
         }
         dat <- tidyr::separate(data = dat, col = "item", sep = ":", into = c("var1", "var2", "add")) |> subset(xsi != 99)
         i5  <- which(!is.na(dat[,"add"]))
         stopifnot(length(i5)>0)
         dat[i5,"var1"] <- paste0(dat[i5,"var1"], "_X_",eatTools::removeNumeric(dat[i5,"add"]), "_", eatTools::removeNonNumeric(dat[i5,"add"]))
         datL<- dat |> dplyr::select(-tidyselect::any_of(c("add", "item"))) |> reshape2::melt(id.vars = c("var1", "var2", "isItem"), measure.vars = c("xsi", "se.xsi"), variable.name = "derived.par") |> dplyr::mutate(par = "est", source="tam", type="fixed", indicator.group="items", group=NA, model = attr(runModelObj, "defineModelObj")[["analysis.name"]]) |>  dplyr::mutate_at(.vars = "derived.par", .funs = car::recode, recodes = "'xsi'=NA; 'se.xsi'='se'")
         i6  <- grep("step", datL[,"var2"])
         datL[i6,"var2"] <- paste0("Cat", as.numeric(eatTools::removeNonNumeric(datL[i6,"var2"])))
    ### jetzt das zzzzz wieder entfernen
         datL[,"var1"] <- gsub(paste0("ZZ", attr(runModelObj, "defineModelObj")[["all.Names"]][["DIF.free"]]), attr(runModelObj, "defineModelObj")[["all.Names"]][["DIF.free"]], datL[,"var1"])
    ### DIF modelle sollten immer nur eindimensional sein
         stopifnot(length(unique(qL[,"dimensionName"])) ==1)
         datL[which(datL[,"isItem"] == TRUE),"group"] <- unique(qL[,"dimensionName"])
         datL[,"isItem"] <- NULL
         ret <- list(shw1 = datL, shw2 = NULL, shw3 = NULL)                     ### das nur, damit es konsistent zu den anderen Rueckgaben ist und ge-rbinded werden kann
         return(ret)}

getTamItempars_conv <- function(runModelObj, qL, qMatrix) {
         if(is.null(attr(runModelObj, "defineModelObj")[["all.Names"]][["DIF.var"]])) {
    ### partial credit auslesen
              ttLong<- NULL                                                     ### initialisieren
              if(attr(runModelObj, "defineModelObj")[["irtmodel"]] %in% c("PCM", "PCM2", "GPCM", "GPCM.groups")) {
                 tt    <- TAM::tam.threshold(runModelObj, prob.lvl=0.625)       ### 0.625 entsprechend Bista-Konvention
                 ttLong<- data.frame(item = rownames(tt), tt, stringsAsFactors = FALSE) |> reshape2::melt(id.vars = "item", na.rm=TRUE, variable.name = "var2", value.name = "thurstone")
                 items <- eatTools::crop(stringr::str_remove(rownames(runModelObj[["xsi"]]), pattern="step[:digit:]{1}$|Cat[:digit:]{1}$"), "_")
                 var2  <- car::recode(eatTools::crop(stringr::str_remove(rownames(runModelObj[["xsi"]]), pattern = items), "_"), "''=NA")
                 if(all(is.na(var2))) {
                    cli::cli_warn(c("Cannot identify item category from 'xsi'-slot of the fitted TAM object. ",  "x"=paste0("Possible reason: irtmodel = '",attr(runModelObj, "defineModelObj")[["irtmodel"]],"' was used even though the data are dichotomous."), "i" = "Solution: item category will be defaulted to 'Cat1' for all items."))
                    var2 <- "Cat1"
                 }
              } else {
                 items <- rownames(runModelObj[["xsi"]])
                 var2  <- "Cat1"
              }
              xsis <- merge(data.frame ( item = items, var2=var2, runModelObj[["xsi"]], stringsAsFactors = FALSE), qL[,-match("value", colnames(qL))],  by.x = "item", by.y = colnames(qMatrix)[1], all = TRUE)
              if(!is.null(ttLong)) {xsis <- eatTools::mergeAttr(xsis, ttLong, by=c("item", "var2"), setAttr=FALSE, verbose=FALSE)}
         }  else  {                                                             ### bei DIF anders mergen
              xsis <- mergeDimensionIfDIF (dat = data.frame ( item = rownames(runModelObj[["xsi"]]), runModelObj[["xsi"]], var2 = "Cat1", stringsAsFactors = FALSE), qmatLong = qL[,-match("value", colnames(qL))], datMergingVar="item", remove = "toMerge")
         }
         xsis[,"par"] <- "est"
         ind  <- which(xsis[,"se.xsi"] ==0)
         if(length(ind)>0) {xsis[ind,"par"] <- "offset"}
         shw1 <- data.frame ( model = attr(runModelObj, "defineModelObj")[["analysis.name"]], source = "tam", var1 = xsis[,"item"], var2 = xsis[,"var2"] , type = "fixed", indicator.group = "items", group = xsis[,"dimensionName"], par = xsis[,"par"],  derived.par = NA, value = xsis[,"xsi"], stringsAsFactors = FALSE)
         shw2 <- data.frame ( model = attr(runModelObj, "defineModelObj")[["analysis.name"]], source = "tam", var1 = xsis[,"item"], var2 = xsis[,"var2"] , type = "fixed", indicator.group = "items", group = xsis[,"dimensionName"], par = xsis[,"par"],  derived.par = "se", value = xsis[,"se.xsi"], stringsAsFactors = FALSE)
         if("thurstone" %in% colnames(xsis)) {
            shw3 <- data.frame ( model = attr(runModelObj, "defineModelObj")[["analysis.name"]], source = "tam", var1 = xsis[,"item"], var2 = xsis[,"var2"] , type = "fixed", indicator.group = "items", group = xsis[,"dimensionName"], par = xsis[,"par"],  derived.par = "thurstone", value = xsis[,"thurstone"], stringsAsFactors = FALSE)
         } else {
            shw3 <- NULL
         }                                                                      ### wenn DIF: items umbenennen
         if ( !is.null(attr(runModelObj, "defineModelObj")[["all.Names"]][["DIF.var"]])) {
               shw1 <- renameDifParameters (dat=shw1, qmatLong = qL[,-match("value", colnames(qL))])
               shw2 <- renameDifParameters (dat=shw2, qmatLong = qL[,-match("value", colnames(qL))])
         }
         if(attr(runModelObj, "defineModelObj")[["irtmodel"]] %nin% c("PCM", "PCM2", "GPCM", "GPCM.groups")) {
            toOff<- shw2[ which(shw2[,"value"] == 0 ), "var1"]                  ### verankerte Parameter identifizieren
            if(length(toOff)>0) {
               shw1[match(toOff, shw1[,"var1"]), "par"] <- "offset"
               shw2  <- shw2[-which(shw2[,"value"] == 0 ),] }                   ### entferne Zeilen aus shw2, die in der "value"-Spalte NA haben, danach: p-Werte einfuegen
         }
         return(list ( shw1=shw1, shw2=shw2, shw3=shw3))}

### Teilfunktionen fuer 'getTamResults()' zum Auslesen der Itemparameter (Schwierigkeiten, p-Werte) auslesen
### DIF + partial credit funktioniert noch nicht
getTamItempars    <- function(runModelObj, qL, qMatrix, leseAlles) {
         if(leseAlles == FALSE) {return(NULL)}                                  ### wenn kein DIF: konventionell mergen
         if(!is.null(attr(runModelObj, "defineModelObj")[["all.Names"]][["DIF.var"]]) && attr(runModelObj, "defineModelObj")[["irtmodel"]] %in% c("PCM", "PCM2", "GPCM", "GPCM.groups") ) {
    ### hierfuer braucht es wahrscheinlich eine komplett neue Funktion
            ret <- getTamItemparsDIF_PC(runModelObj=runModelObj, qL=qL, qMatrix=qMatrix)
         } else {
            ret <- getTamItempars_conv(runModelObj=runModelObj, qL=qL, qMatrix=qMatrix)
         }
         return(ret)}

### called by getTamItempars() and getTamInfit ---------------------------------

mergeDimensionIfDIF <- function(dat, qmatLong, datMergingVar, remove) {
  dat[,datMergingVar]    <- as.character(dat[,datMergingVar])
  dat[,"toMerge"] <- eatTools::halveString(dat[,datMergingVar], ":", first=TRUE)[,1]
  dat  <- merge(dat, qmatLong[,c("item", "dimensionName")], by.x = "toMerge", by.y = "item", all.x = TRUE)
  dat  <- dat[,-match(remove, colnames(dat))]
  return(dat)}

### called by getTamItempars()  ------------------------------------------------

renameDifParameters <- function(dat, qmatLong) {
  indD5<- setdiff( 1:nrow(dat), grep(":DIF", dat[,"var1"]))
  indD5<- setdiff( dat[indD5,"var1"], qmatLong[,"item"])
  to   <- eatTools::removePattern(string = indD5, pattern = "DIF_")
  to1  <- eatTools::removeNumeric(to)
  to2  <- eatTools::removeNonNumeric(to)
  indD5<- data.frame ( from = indD5, to = paste(to1, to2, sep="_"), stringsAsFactors = FALSE)
  recSt<- paste("'",indD5[,"from"] , "' = '" , indD5[,"to"],"'", collapse="; ",sep="")
  indD <- grep(":DIF", dat[,"var1"])
  indD2<- eatTools::halveString(dat[indD,"var1"], pattern = ":DIF_", first=TRUE)
  indD3<- eatTools::removeNumeric(indD2[,2])
  indD4<- eatTools::removeNonNumeric(indD2[,2])
  dat[indD,"var1"] <- paste("item_", indD2[,1], "_X_", paste(indD3, indD4, sep="_"), sep="")
  dat[,"var1"]     <- car::recode(dat[,"var1"], recSt)
  return(dat)}

### ----------------------------------------------------------------------------

getTamDescriptives <- function(runModelObj, qL, qMatrix, leseAlles, software) {
         if(leseAlles == FALSE || is.null ( attr(runModelObj, "defineModelObj")[["deskRes"]] )) {return(NULL)}
         deskR<- merge(attr(runModelObj, "defineModelObj")[["deskRes"]], qL[,-match("value", colnames(qL))],  by.x = "item.name", by.y = colnames(qMatrix)[1], all = TRUE)
         var2 <- compatibility1(dat=deskR, name="category")
         if(!is.null(attr(runModelObj, "defineModelObj")[["all.Names"]][["DIF.free"]])) {
            deskR[,"item.name"] <- eatTools::recodeLookup(deskR[,"item.name"], data.frame(alt = paste0("ZZ", attr(runModelObj, "defineModelObj")[["all.Names"]][["DIF.free"]]), neu = attr(runModelObj, "defineModelObj")[["all.Names"]][["DIF.free"]]))
         }
         shw3 <- data.frame ( model = attr(runModelObj, "defineModelObj")[["analysis.name"]], source = software, var1 = as.character(deskR[,"item.name"]), var2 = var2 , type = "fixed", indicator.group = "items", group = deskR[,"dimensionName"], par = "itemP",  derived.par = NA, value = deskR[,"item.p"], stringsAsFactors = FALSE)
         shw4 <- data.frame ( model = attr(runModelObj, "defineModelObj")[["analysis.name"]], source = software, var1 = as.character(deskR[,"item.name"]), var2 = var2, type = "fixed", indicator.group = "items", group = deskR[,"dimensionName"], par = "Nvalid",  derived.par = NA, value = deskR[,"valid"], stringsAsFactors = FALSE)
    ### Achtung! wenn in dem 'deskRes'-Objekt noch mehr p-Werte (schulformspezifische p-Werte drinstehen, werden die jetzt auch in die Ergebnisstruktur eingetragen)
         cols <- setdiff ( colnames(deskR)[grep("^item.p", colnames(deskR))], "item.p")
         if ( length ( cols ) > 0 ) {
              colsR <- data.frame ( original = cols, reduziert = eatTools::removePattern ( string = cols, pattern = "item.p.") , stringsAsFactors = FALSE)
              shw31 <- do.call("rbind", apply ( colsR, MARGIN = 1, FUN = function ( zeile ) { data.frame ( model = attr(runModelObj, "defineModelObj")[["analysis.name"]], source = software, var1 = as.character(deskR[,"item.name"]), var2 = zeile[["reduziert"]] , type = "fixed", indicator.group = "items", group = deskR[,"dimensionName"], par = "itemP",  derived.par = NA, value = deskR[,zeile[["original"]]], stringsAsFactors = FALSE) }))
              return(rbind(shw3, shw4, shw31))
         }  else  {
              return(rbind(shw3, shw4))
         } }

### ----------------------------------------------------------------------------
getTamDiscrim <- function(runModelObj, qL, qMatrix, leseAlles, software) {
         if(leseAlles == FALSE || is.null ( attr(runModelObj, "defineModelObj")[["discrim"]] )) {return(NULL)}
         discR<- merge( attr(runModelObj, "defineModelObj")[["discrim"]] , qL[,-match("value", colnames(qL))],  by.x = "item.name", by.y = colnames(qMatrix)[1], all = TRUE)
         if(!is.null(attr(runModelObj, "defineModelObj")[["all.Names"]][["DIF.free"]])) {
            discR[,"item.name"] <- eatTools::recodeLookup(discR[,"item.name"], data.frame(alt = paste0("ZZ", attr(runModelObj, "defineModelObj")[["all.Names"]][["DIF.free"]]), neu = attr(runModelObj, "defineModelObj")[["all.Names"]][["DIF.free"]]))
         }
         shw5 <- data.frame ( model = attr(runModelObj, "defineModelObj")[["analysis.name"]], source = software, var1 = discR[,"item.name"], var2 = NA , type = "fixed", indicator.group = "items", group = discR[,"dimensionName"], par = "itemDiscrim",  derived.par = NA, value = discR[,"item.diskrim"], stringsAsFactors = FALSE)
         return(shw5)}

### ----------------------------------------------------------------------------

getTam2plDiscrim <- function(runModelObj, qMatrix, leseAlles, regr, omitRegr) {
         if(leseAlles == FALSE || !attr(runModelObj, "defineModelObj")[["irtmodel"]] %in% c("2PL", "2PL.groups", "GPCM", "GPCM.groups", "3PL") ) {return(NULL)}
         shw6 <- do.call("rbind", lapply (  1 : length(colnames(qMatrix)[-1] ) , FUN = function(dims) {
                 if ( isFALSE(omitRegr) ) {                                     ### wenn omitRegr == FALSE, werden die Diskriminationsparameter aus diesem Objekt,
                      obj <- regr[["B"]]                                        ### ansonsten aus dem direkten TAM-Rueckgabeobjekt ausgelesen
                 } else {                                                       ### wenn omitRegr == FALSE, kommen die Diskriminationen als data.frame,
                      obj <- as.data.frame ( runModelObj[["B"]])                ### andernfalls als array, muss also umgewandelt werden
                      colnames(obj) <- paste0("B.", gsub("Dim0", "Dim", colnames(obj)))
                      obj[,"item"]  <- rownames(obj)                            ### Spalten rauswerfen, in denen ausschliesslich nullen stehen
                      isNull        <- which(sapply(obj, FUN = function ( x ) { all(x==0)})==TRUE)
                      if (length (isNull)>0) {
                          obj <- obj[,-isNull]
                      }
                 }
                 cols  <- grep(paste0(".Dim",dims,"$" ), colnames(obj), value=TRUE)
                 tamMat<- obj[,c("item",cols)]
                 weg   <- which(tamMat[,2] == 0)
                 if(length(weg)>0) {tamMat <- tamMat[-weg,]}
                 shw6D <- data.frame ( model = attr(runModelObj, "defineModelObj")[["analysis.name"]], source = "tam", var1 = tamMat[,"item"], var2 = NA , type = "fixed", indicator.group = "items", group = colnames(qMatrix)[dims+1], par = "estSlope",  derived.par = NA, value = tamMat[,2], stringsAsFactors = FALSE)
                 if (ncol(tamMat) >= 3 && !all(tamMat[,3] == 0)) {
                     shw6se<- data.frame ( model = attr(runModelObj, "defineModelObj")[["analysis.name"]], source = "tam", var1 = tamMat[,"item"], var2 = NA , type = "fixed", indicator.group = "items", group = colnames(qMatrix)[dims+1], par = "estSlope",  derived.par = "se", value = tamMat[,3], stringsAsFactors = FALSE)
                 }  else  {
                     shw6se<- NULL
                 }
                 return(rbind(shw6D, shw6se)) }))
         return(shw6)}


### ----------------------------------------------------------------------------
getTamInfit    <- function(runModelObj, qL, qMatrix, leseAlles, omitFit, seed) {
         if(leseAlles == FALSE || omitFit == TRUE ) {return(NULL)}
         infit<- tam.fit(runModelObj, progress=FALSE, seed=seed)                ### Achtung: wenn DIF-Analyse, dann misslingt untere Zeile: Workarond! ... ausserdem separate behandlung fuer partial credit
         if(!is.null(attributes(runModelObj)[["defineModelObj"]][["irtmodel"]]) && attributes(runModelObj)[["defineModelObj"]][["irtmodel"]] %in% c("PCM", "PCM2", "GPCM", "GPCM.groups")) {
            fits <- infit[["itemfit"]] |> dplyr::mutate(var2 = NA)
            ind  <- grep("Cat|step", fits[,"parameter"])
            fits[ind,"var2"] <- eatTools::halveString(fits[ind,"parameter"], "_", first = FALSE)[,2]
            fits[ind,"parameter"] <- eatTools::crop(stringr::str_remove_all(string = fits[ind,"parameter"], pattern =  fits[ind,"var2"]), "_")
            fits <- merge(fits, qL[,-match("value", colnames(qL))],  by.x = "parameter", by.y = colnames(qMatrix)[1], all = TRUE)
         } else {
            fits <- data.frame(var2 = NA, merge(infit[["itemfit"]], qL[,-match("value", colnames(qL))],  by.x = "parameter", by.y = colnames(qMatrix)[1], all = TRUE), stringsAsFactors = FALSE)
         }
         if ( is.null(attr(runModelObj, "defineModelObj")[["all.Names"]][["DIF.var"]])) {           ### wenn kein DIF: mergen
              ret  <- rbind(data.frame ( model = attr(runModelObj, "defineModelObj")[["analysis.name"]], source = "tam", var1 = fits[,"parameter"], var2 = fits[,"var2"] , type = "fixed", indicator.group = "items", group = fits[,"dimensionName"], par = "est",  derived.par = "infit", value = fits[,"Infit"], stringsAsFactors = FALSE),
                            data.frame ( model = attr(runModelObj, "defineModelObj")[["analysis.name"]], source = "tam", var1 = fits[,"parameter"], var2 = fits[,"var2"] , type = "fixed", indicator.group = "items", group = fits[,"dimensionName"], par = "est",  derived.par = "outfit", value = fits[,"Outfit"], stringsAsFactors = FALSE))
         }  else  {                                                             ### wenn DIF: workaround ... DIF-Parameter umbenennen, so dass es konsistent zu "getConquestResults" ist
              ret  <- rbind(data.frame ( model = attr(runModelObj, "defineModelObj")[["analysis.name"]], source = "tam", var1 = infit$itemfit[,"parameter"], var2 = fits[,"var2"] , type = "fixed", indicator.group = "items", group = NA, par = "est",  derived.par = "infit", value = infit$itemfit[,"Infit"], stringsAsFactors = FALSE),
                            data.frame ( model = attr(runModelObj, "defineModelObj")[["analysis.name"]], source = "tam", var1 = infit$itemfit[,"parameter"], var2 = fits[,"var2"] , type = "fixed", indicator.group = "items", group = NA, par = "est",  derived.par = "outfit", value = infit$itemfit[,"Outfit"], stringsAsFactors = FALSE) )
              ret  <- mergeDimensionIfDIF(dat=ret, qmatLong=qL[,-match("value", colnames(qL))], datMergingVar="var1", remove = c("group", "toMerge"))
              colnames(ret) <- car::recode(colnames(ret), "'dimensionName'='group'")
              ret  <- renameDifParameters(dat=ret, qmatLong=qL[,-match("value", colnames(qL))])
         }
         return(ret)}

### ----------------------------------------------------------------------------

getTamPopPar    <- function(runModelObj, qMatrix, leseAlles) {
  if(leseAlles == FALSE ) {return(NULL)}
  if(ncol(qMatrix) == 2) {
    ret  <- data.frame ( model = attr(runModelObj, "defineModelObj")[["analysis.name"]], source = "tam", var1 = colnames(qMatrix)[2], var2 = NA , type = "distrpar", indicator.group = NA, group = "persons", par = "var",  derived.par = NA, value = runModelObj[["variance"]][1,1] , stringsAsFactors = FALSE)
  }  else  {
    cov1 <- runModelObj[["variance"]]
    colnames(cov1) <- colnames(qMatrix)[-1]
    rownames(cov1) <- colnames(qMatrix)[-1]
    cor1 <- cov2cor(cov1)
    for (ii in 1:nrow(cor1))   {
      cor1[ii,ii:ncol(cor1)] <- NA}
    cor1 <- reshape2::melt(cor1, measure.vars = colnames(cor1), na.rm=TRUE)
    vars <- Matrix::diag(cov1)
    ret  <- data.frame ( model = attr(runModelObj, "defineModelObj")[["analysis.name"]], source = "tam", var1 = c(names(vars),as.character(cor1[,"Var1"])) , var2 = c(rep(NA, length(vars)), as.character(cor1[,"Var2"])) , type = "random", indicator.group = NA, group = "persons", par = c(rep("var",length(vars)), rep("correlation", nrow(cor1))) ,  derived.par = NA, value = c(unlist(vars), cor1[,"value"]), stringsAsFactors = FALSE)
  }
  return(ret)}

### ----------------------------------------------------------------------------

getTamRegPar    <- function(runModelObj, leseAlles, qMatrix, omitRegr, regr) {
  if(leseAlles == FALSE || omitRegr == TRUE ) {return(NULL)}
  if( !isTRUE(all.equal ( dim(runModelObj$beta) , c(1,1))))  {
    regr <- data.frame ( reg.var = rownames(regr$beta), regr$beta, stringsAsFactors = FALSE)
    regr <- reshape2::melt(regr, id.vars = "reg.var", na.rm=TRUE)
    regr2<- data.frame ( par = "est", derived.par = car::recode(unlist(lapply(strsplit(as.character(regr[,"variable"]),"\\."), FUN = function ( l ) {l[1]})), "'se'='se'; else=NA"), group = colnames(qMatrix)[as.numeric(eatTools::removePattern( string = unlist(lapply(strsplit(as.character(regr[,"variable"]),"\\."), FUN = function ( l ) {l[2]})), pattern = "Dim")) + 1], regr, stringsAsFactors = FALSE)
    regr3<- data.frame ( model = attr(runModelObj, "defineModelObj")[["analysis.name"]], source = "tam", var1 = regr2[,"reg.var"], var2 = NA , type = "regcoef", indicator.group = NA, group = regr2[,"group"], par = regr2[,"par"],  derived.par = regr2[,"derived.par"], value = regr2[,"value"] , stringsAsFactors = FALSE)
  }  else {
    return(NULL)
  }
  return(regr3)}

### ----------------------------------------------------------------------------

getTamModInd    <- function(runModelObj, leseAlles) {
  if(leseAlles == FALSE ) {return(NULL)}
  return(data.frame ( model = attr(runModelObj,"defineModelObj")[[ "analysis.name"]], source = "tam", var1 = NA, var2 = NA , type = "model", indicator.group = NA, group = NA, par = c("deviance", "Npar", "AIC", "BIC"), derived.par = NA, value = unlist(runModelObj[["ic"]][c("deviance", "Npars", "AIC", "BIC")]), stringsAsFactors = FALSE))}

### ----------------------------------------------------------------------------

getTamWles <- function(runModelObj, qMatrix, leseAlles, omitWle) {
         if(leseAlles == FALSE || omitWle == TRUE ) {return(NULL)}
         txt  <- capture.output(wle  <- tam.wle(runModelObj, progress = FALSE)) ### Achtung: im eindimensionalen Fall enthalten die Spaltennamen keine Benennung der Dimension
         eind1<- ncol(wle) == 7                                                 ### ist das eindimensional?
         if(isTRUE(eind1)) {
            cols <- grep("^PersonScores$|^PersonMax$|^theta$|^error$|^WLE.rel$", colnames(wle))
            stopifnot(length(cols) == 5)
            colnames(wle)[cols] <- paste(colnames(wle)[cols], ".Dim01", sep="")
         }
         weg1 <- grep("WLE.rel", colnames(wle))
         wleL <- reshape2::melt(wle, id.vars = "pid", measure.vars = colnames(wle)[-c(1:2,weg1)], na.rm=TRUE)
         wleL[,"group"] <- colnames(qMatrix)[as.numeric(eatTools::removePattern(string = unlist(lapply(strsplit(as.character(wleL[,"variable"]),"\\."), FUN = function (l) {l[2]})), pattern = "Dim"))+1]
         trans<- na.omit(unique(data.frame ( original = unlist(lapply(strsplit(as.character(wleL[,"variable"]),"\\."), FUN = function (l) {l[2]})), uebersetzt = wleL[,"group"], stringsAsFactors = FALSE)))
         wleL[,"par"]   <- car::recode(unlist(lapply(strsplit(as.character(wleL[,"variable"]),"\\."), FUN = function (l) {l[1]})), "'PersonScores'='NitemsSolved'; 'PersonMax'='NitemsTotal'; 'theta'='wle'; 'error'='wle'")
         wleL[,"derived.par"] <- car::recode(unlist(lapply(strsplit(as.character(wleL[,"variable"]),"\\."), FUN = function (l) {l[1]})), "'theta'='est'; 'error'='se';else=NA")
    ### in partial credit entspricht 'PersonMax' nicht der Gesamtzahl der Items der Domaene, muss also aus q matrix rekonstruiert werden
         wleL <- addItemsViewedPerDomain(wleL = wleL, runModelObj=runModelObj)
         rel  <- reshape2::melt(as.data.frame ( wle)[1,weg1], na.rm = TRUE) |> suppressMessages()
         if ( "variable" %in% colnames(rel)) {                                  ### das Auslesen der Dimensionsnamen fuer den ein- und zweidimensionalen Fall (Objekt 'trans') ist noch nicht wirklich schoen, muesste gegebenenfalls (wenn mal Zeit ist) elegantisiert werden
               rel[,"original"] <- unlist(lapply(strsplit(as.character(rel[,"variable"]),"\\."), FUN = function (l) {l[length(l)]}))
               rel  <- merge(rel, trans, by="original", all=TRUE)
         }  else  {
               rel[,"uebersetzt"] <- colnames(qMatrix)[-1]
         }
         res  <- data.frame ( model = attr(runModelObj, "defineModelObj")[["analysis.name"]], source = "tam", var1 = c(wleL[,"pid"],rep(NA,nrow(rel))), var2 = NA , type = c(rep("indicator",nrow(wleL)), rep("tech", nrow(rel))), indicator.group = "persons", group = c(wleL[,"group"],rel[,"uebersetzt"]), par = c(wleL[,"par"],rep("wle", nrow(rel))),  derived.par = c(wleL[,"derived.par"],rep("rel",nrow(rel))), value = c(wleL[,"value"] ,rel[,"value"]), stringsAsFactors = FALSE)
         return(res)}

addItemsViewedPerDomain <- function(wleL, runModelObj){
   if(grepl("PCM|RSM", runModelObj[["irtmodel"]], ignore.case=TRUE)) {
      if(!all(unique(wleL[,"group"]) %in% unique(attr(runModelObj, "defineModelObj")[["viewed"]][,"dim"]))) {
          cat(paste0("Cannot match dimensions of Q matrix ('",paste(unique(attr(runModelObj, "defineModelObj")[["viewed"]][,"dim"]), collapse="', '"), "') with groups in WLE object ('",paste(unique(wleL[,"group"]), collapse="', '"),"'). WLE object will not contain valid number of items presented per person and per dimension.\n"))
      } else { 
          wleX <- merge(wleL[which(wleL[,"par"] == "NitemsTotal"),], attr(runModelObj, "defineModelObj")[["viewed"]], by.x = c("pid", "group"), by.y = c(attr(runModelObj, "defineModelObj")[["all.Names"]][["ID"]], "dim"), all=TRUE)
          if(any(is.na(wleX[,"viewed"]))) {wleX[which(is.na(wleX[,"viewed"])),"viewed"] <- 0}
          wleL <- eatTools::rbind_common(wleL[which(wleL[,"par"] != "NitemsTotal"),], wleX)
      }   
   }
   return(wleL)}


### ----------------------------------------------------------------------------

getTamPVs <- function ( runModelObj, qMatrix, leseAlles, omitPV, pvMethod, tam.pv.arguments) {
  if(omitPV == TRUE ) {return(NULL)}
  for ( i in names( tam.pv.arguments )) { assign(i, tam.pv.arguments[[i]]) }
  if(leseAlles == TRUE ) {
    if ( pvMethod == "regular" ) {
      do   <- paste ( "tam.pv ( ", paste(names(formals(tam.pv)), car::recode ( names(formals(tam.pv)), "'tamobj'='runModelObj'"), sep =" = ", collapse = ", "), ")",sep="")
    } else {
      if ( is.null ( attr(runModelObj, "Y") ) ) {
        warning("Conditioning model was not defined ('Y' is NULL).")
        Y1 <- NULL
      } else {
        Y1 <- data.frame ( intercpt = 1, attr(runModelObj, "Y"))
      }
      do   <- paste ( "tam.pv.mcmc ( ", paste(names(formals(tam.pv.mcmc)), car::recode ( names(formals(tam.pv.mcmc)), "'tamobj'='runModelObj'; 'Y'='Y1'"), sep =" = ", collapse = ", "), ")",sep="")
    }
  }  else  {
    class(runModelObj) <- "list"
    stopifnot ( pvMethod == "bayesian")
    do   <- paste ( "tam.pv.mcmc ( ", paste(names(formals(tam.pv.mcmc)), car::recode ( names(formals(tam.pv.mcmc)), "'tamobj'='runModelObj'; 'Y'='runModelObj[[\"Y\"]]'; 'nplausible'='attr(runModelObj, \"defineModelObj\")[[\"n.plausible\"]]'"), sep =" = ", collapse = ", "), ")",sep="")
  }
  pv   <- eval(parse(text=do))
  pvL  <- reshape2::melt(pv$pv, id.vars = "pid", na.rm=TRUE)
  pvL[,"PV.Nr"] <- as.numeric(eatTools::removePattern(string = unlist(lapply(strsplit(as.character(pvL[,"variable"]),"\\."), FUN = function (l) {l[1]})), pattern = "PV"))
  pvL[,"group"] <- colnames(qMatrix)[as.numeric(eatTools::removePattern(string = unlist(lapply(strsplit(as.character(pvL[,"variable"]),"\\."), FUN = function (l) {l[2]})), pattern = "Dim"))+1]
  res <- data.frame ( model = attr(runModelObj, "defineModelObj")[["analysis.name"]], source = "tam", var1 = pvL[,"pid"], var2 = NA , type = "indicator", indicator.group = "persons", group = pvL[,"group"], par = "pv",  derived.par = paste("pv", pvL[,"PV.Nr"],sep=""), value = pvL[,"value"] , stringsAsFactors = FALSE)
  return(res)}

### ----------------------------------------------------------------------------

getTamEAPs <- function ( runModelObj, qMatrix, leseAlles = leseAlles) {
  if(leseAlles == FALSE ) {return(NULL)}
  eaps <- runModelObj[["person"]]
  eind1<- ncol(eaps) == 7
  if(eind1 == TRUE) {
    cols <- grep("EAP$", colnames(eaps))
    stopifnot(length(cols) == 2)
    colnames(eaps)[cols] <- paste(colnames(eaps)[cols], ".Dim1", sep="")
  }
  eaps <- reshape2::melt(eaps, id.vars = "pid", measure.vars = grep("EAP", colnames(eaps)), na.rm=TRUE)
  eaps[,"tam"]      <- eatTools::halveString(string = as.character(eaps[,"variable"]), pattern = "\\.", first = FALSE)[,"X2"]
  eaps[,"dimnumber"]<- as.numeric(eatTools::removePattern ( eaps[,"tam"], "Dim"))
  eaps[,"group"]    <- colnames(qMatrix)[eaps[,"dimnumber"] + 1]
  checkmate::assert_numeric(unique(eaps[,"dimnumber"]), len = ncol(qMatrix)-1, any.missing = FALSE)
  eaps[,"par"]      <- "est"
  eaps[grep("^SD.",as.character(eaps[,"variable"])),"par"]   <- "se"
  res  <- data.frame ( model = attr(runModelObj, "defineModelObj")[["analysis.name"]], source = "tam", var1 = eaps[,"pid"], var2 = NA , type = "indicator", indicator.group = "persons", group = eaps[,"group"], par = "eap", derived.par = eaps[,"par"], value = eaps[,"value"] , stringsAsFactors = FALSE)
  if (ncol(qMatrix)>2) {
    grp <-  eatTools::recodeLookup(names(runModelObj[["EAP.rel"]]), unique(eaps[,c("tam", "group")]))
  } else {
    stopifnot(length(unique(eaps[,"group"])) == 1)
    grp <- unique(eaps[,"group"])
  }
  res  <- rbind(res, data.frame ( model = attr(runModelObj, "defineModelObj")[["analysis.name"]], source = "tam", var1 = NA, var2 = NA , type = "tech", indicator.group = "persons", group = grp, par = "eap", derived.par = "rel", value = runModelObj[["EAP.rel"]] , stringsAsFactors = FALSE) )
  return(res)}

### ----------------------------------------------------------------------------

getTamQ3 <- function(runModelObj, leseAlles, shw1, Q3, q3MinObs, q3MinType){
         if(leseAlles == FALSE || Q3 == FALSE) {return(NULL)}
         nObs <- NULL                                                           ### untere Zeile: paarweise Anzahl Beobachtungen je Itempaar
         if(q3MinObs > 1 ) {nObs<- fast_pairwise_tables(runModelObj[["resp"]])}
         mat  <- tam.modelfit(tamobj = runModelObj, progress = FALSE )
         matL <- reshapeQ3(mat = mat$Q3.matr, q3MinObs = q3MinObs, q3MinType = q3MinType, nObs = nObs)
         if( nrow(matL)>0) {
             res  <- data.frame ( model = attr(runModelObj, "defineModelObj")[["analysis.name"]], source = "tam", var1 = matL[,"Var1"], var2 = matL[,"Var2"] , type = "fixed",indicator.group = "items", group = paste(names(table(shw1[,"group"])), collapse="_"), par = "q3", derived.par = NA, value = matL[,"value"] , stringsAsFactors = FALSE)
         }  else  {
             res  <- NULL
         }
         return(res)}

### Hilfsfunktion, die Zeilen findet, wo ein Item Teil des Parameternamens ist
findItemRows <- function(qMatrix, dataFrame, colQ, colDF, index2 = NULL) {
         ind <- unlist(lapply(qMatrix[,colQ], FUN = function(item) {
                i1 <- which(grepl(item, dataFrame[,colDF]))
                if(!is.null(index2)) {
                   i2 <- setdiff(1:nrow(dataFrame), which(grepl(index2, dataFrame[,colDF])))
                   i3 <- intersect(i1, i2)
                   stopifnot(length(i3) <= 2)
                } else {
                   i3 <- i1
                }
                return(i3)}))
         stopifnot(length(ind) == length(unique(ind)))
         return(ind)}
