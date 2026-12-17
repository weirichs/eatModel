equat1pl<- function ( results , prmNorm , item = NULL, domain = NULL, testlet = NULL, cat=NULL, value = NULL, excludeLinkingDif = TRUE, difBound = 1, iterativ = FALSE, method = c("Mean.Mean", "Haebara", "Stocking.Lord", "robust", "Haberman"),
           itemF = NULL, domainF = NULL, testletF = NULL, valueF = NULL, estimation=c("OLS", "BSQ", "HUB", "MED", "LTS", "L1", "L0"), b_trim=Inf, lts_prop=.5, removeInconCat = TRUE) {
           estimation <- match.arg(estimation)
           method     <- match.arg(method)
### checking/assering the arguments --------------------------------------------
  estimation <- match.arg(estimation)
  method     <- match.arg(method)

  # data frame (from getResults() or df with parameters of focus group)
  results<- eatTools::makeDataFrame(results)
  lapply(c(itemF, domainF, testletF, valueF), checkmate::assert_vector, null.ok = TRUE)

  # columns for data frame 'prmNorm' with normed anchor item parameters
  lapply(c(item, domain, testlet, value), checkmate::assert_vector, null.ok = TRUE)

  checkmate::assert_numeric(difBound, len = 1)

  # logicals
  lapply(c(excludeLinkingDif, iterativ), checkmate::assert_logical, len = 1)

  # if method = "Haberman"
  lapply(c(b_trim, lts_prop), checkmate::assert_numeric, len = 1)
    ### Achtung! Funktion kann (was der default ist) sowohl Output aus 'runModel' weiterverarbeiten oder einfach nur zum Equaten zweiter verschiedener Itemparameterlisten genutzt werden
    ### Also muss die Funktion erstmal rauskriegen, was von beidem gemacht werden soll. Wenn 'isRunM' gleich TRUE, dann default
           isRunM<- all(c("model" , "source" , "var1" , "var2" , "type" , "indicator.group", "group", "par", "derived.par", "value") %in% names(results))
           if(isRunM) {
              nMods <- table(results[,"model"])
              cat(paste("Found ", length(nMods), " model(s).\n   Equating is executed for each dimension in each model separately.\n",sep=""))
              dims  <- unique(unlist(by ( data = results, INDICES = results[,"model"], FUN = function ( x ) { names(table(as.character(itemFromRes(x)[,"dimension"])))})))
              if(is.null(dims)) {
                 dims <- unique(na.omit(results[,"group"]))
                 warning(paste0("Cannot extract dimensions from 'results' object. This should only occur for bayesian plausible values imputation. Assume following dimensions: \n    '",paste(dims, collapse = "', '"),"'."))
              }
    ### jetzt beginnt der Fall, dass einfach nur zwei Itemparameterlisten equatet werden sollen. Dazu transformiert die Funktion den Input 'results' in das
    ### Format, das die Funktion 'itemFromRes()' erzeugt. Zusaetzlich wird eie weitere Spalte 'model' ergaenzt, damit die by-Funktion darueber schleifen kann
           } else {
              resList <- transformItemParListIntoResults (results = results, itemF = itemF, domainF = domainF, testletF = testletF, valueF = valueF)
              results <- resList[["results"]]
              dims    <- nMods <- resList[["dims"]]
           }
           if(missing(prmNorm)) {                                               ### kein Equating: Rueckgabe NULL, 'results' wird durchgeschleift
              if(isFALSE(isRunM)) { stop("No norm parameter defined ('prmNorm' is missing).\n")}
              cat("No norm parameter defined ('prmNorm' is missing). Treat current sample as drawn from the reference population.\n")
    ### Kein equating: baue 'leeres' Rueckgabeobjekt
              items <- by ( data = results, INDICES = results[,"model"], FUN = function ( d ) {
                       dimN <- buildEmptyResultsObject(d=d, method = method, results=results)
                       return(dimN)}, simplify = FALSE)
              ret   <- list(items = items, results = results)                   ### die Klasse des Rueckgabeobjekts heisst hier "eq2tom", das ist das Equatingobjekt
              class(ret) <- c("eq2tom", class(ret))                             ### fuer 2 Messzeitpunkte (time of measurement)
              return(ret)
    ### Equating: baue 'befuelltes' Rueckgabeobjekt
           } else {                                                             ### plausibility checks
                prmNorm<- eatTools::makeDataFrame(prmNorm, verbose=FALSE)
                allN   <- checkItemParLists(prmNorm =prmNorm, item = item, domain = domain, testlet = testlet, value = value, dims=dims, cat=cat)
    ### Fuer jedes Modell und jede Dimension innerhalb jedes Modells findet Equating separat statt
                items <- by(data = results, INDICES = results[,"model"], FUN = function ( d ) {
                         if(isRunM) {
                            it  <- itemFromRes(d)
                         } else {
                            it  <- d
                         }
                         if("estOffset" %in% colnames(it)) {
                            cat(paste("W A R N I N G:  Model '",d[1,"model"],"' was estimated with (at least partially) anchored items parameters. Equating seems questionable.\n",sep=""))
                            d[,"par"] <- car::recode ( d[,"par"], "'offset'='est'")
                            it <- itemFromRes(d)
                         }
                         dimN<- by(data = it, INDICES = it[,"dimension"], FUN = function ( prmDim ) {
                               if(!is.null(allN[["domain"]])) {
                                   prmM<- allN[["prmNorm"]] [ which(allN[["prmNorm"]][,allN[["domain"]]] %in% unique(it[,"dimension"])) ,]
                               }  else  {
                                   prmM<- allN[["prmNorm"]]
                               }
    ### Achtung! Wenn in 'prmNorm' mehrere Kompetenzbereiche equatet werden, und fuer manche Kompetenzbereiche testlets definiert sind und fuer andere nicht,
    ### existiert zwar eine Testletspalte (und der user gibt auch eine an), die hat aber fuer manche Kompetenzbereiche ausschliesslich missings. Wenn das so ist,
    ### sollen nur fuer diesen Kompetenzbereich hier keine Testlets beruecksichtigt werden. Dafuer wird INNERHALB DER SCHLEIFE allN[["testlet"]] auf NULL zurueckgesetzt
                               mess1 <- NULL                                    ### initialisieren
                               if(!is.null(allN[["testlet"]])) {
                                  mrge <- merge(prmDim[,c("item", "dimension")], prmM, by="item", all=FALSE)
                                  stopifnot(nrow(mrge)>0)
                                  if(length(which(is.na(mrge[,allN[["testlet"]]]))) > 0) {
                                     mess1 <- paste0("Domain '",prmDim[1,"dimension"],"': Found ",length(which(is.na(mrge[,allN[["testlet"]]]))), " missing values in '",allN[["testlet"]],"' column of 'prmNorm'. Withdraw from incorporating testlets into linking error computation.")
                                     allN[["testlet"]] <- NULL                  ### obere Zeile: message soll erst spaeter auf die Konsole, wird hier nur erzeugt
                                  }
                               }
    ### wenn es partial credit ist, wird ein neuer Item-Index gebildet aus Item und category
                               if("category" %in% colnames(prmDim) && max(as.numeric(eatTools::removeNonNumeric(prmDim[,"category"]))) > 1)  {
                                  prmDim[, "item"]     <- paste(prmDim[, "item"], prmDim[, "category"], sep="_")
                                  prmM[,"itemOri"]     <- paste(prmM[,allN[["item"]]])
                                  prmM[,allN[["item"]]]<- paste(prmM[,allN[["item"]]], prmM[,allN[["cat"]]], sep="_")
                               }
    ### items muessen unique sein
                               if(length(prmDim[, "item"]) != length(unique(prmDim[, "item"]))) {stop(paste("Items are not unique for model '",as.character(d[1,"model"]),"'.\n",sep=""))}
    ### nur wenn es partial credit ist: checken, dass Kategorienanzahl der gemeinsamen items uebereinstimmt
                               if("category" %in% colnames(prmDim)) {
                                  prmM <- checkCatConsistency(foc = prmDim, ref = prmM, rem = removeInconCat)
                               }
    ### x = focus group, y = reference group                            
                               eq  <- equAux(x = prmDim[ ,c("item", "est")], y = prmM[,c(allN[["item"]], allN[["value"]], allN[["testlet"]])], allN = allN)
                               if(eq[["descriptives"]][["N.Items"]] > 0) {
                                   if(method == "robust") {
                                      prm<- merge(prmM[,c(allN[["item"]], allN[["value"]], allN[["testlet"]])], prmDim[ ,c("item", "est")], by.y="item", by.x = allN[["item"]], all=FALSE)
                                      eqr<- sirt::linking.robust(prm)           ### Haberman: der waehlt das Vorzeichen nach alphabetischer Reihenfolge in "study"
                                   }                                            ### Achtung: fuer Haberman spielt es eine Rolle, wieviele nicht-link-items zusaetzlich mit drin sind
                                   if(method == "Haberman") {                   ### also die Linkingkonstante ist eine andere, wenn man nur die gemeinsamen items im Objekt 'prm' drinhat, oder wenn alle drin sind
                                      prm<- rbind ( data.frame ( study = "norm", item = prmM[,allN[["item"]]], a=1, b = prmM[,allN[["value"]]], stringsAsFactors = FALSE), data.frame ( study = "focus", item = prmDim[ ,"item"], a=1, b = prmDim[ ,"est"], stringsAsFactors = FALSE))
                                      eqh<- sirt::linking.haberman(prm, progress = FALSE, estimation = estimation, b_trim=b_trim, lts_prop=lts_prop)
                                   }
                               }
                               if(method %in% c("Mean.Mean", "Haebara", "Stocking.Lord")) {
                                   dif <- eq[["anchor"]][,"TransfItempar.Gr1"] - eq[["anchor"]][,"Itempar.Gr2"]
                                   prbl<- which(abs(dif) > difBound)
                               }  else  {
                                   if ( eq[["descriptives"]][["N.Items"]] == 0) { eqr <- eqh <- NULL}
                               }
    ### Konsolenoutput (Teil 1) erstellen
                               foo <- printToConsole(d=d, nMods=nMods, it=it, prmDim=prmDim, eq=eq, allN=allN, method=method, estimation=estimation, eqh=eqh, eqr=eqr, mess1=mess1)
    ### Gibt es Items mit linking dif?
                               if(method != "robust" && method != "Haberman" && length(prbl) > 0) {
                                    eld  <- handleLinkingDif(prmDim=prmDim,prbl=prbl, eq=eq, difBound=difBound, dif=dif, method=method, excludeLinkingDif=excludeLinkingDif, iterativ=iterativ,prmM=prmM, allN=allN)
                               }  else  {                                       ### hier folgt der Abschnitt, wenn es keine Linking-Dif Items gibt bzw. wenn methode 'robust' ist
                                    eld  <- noLinkingDif(method=method, eq=eq, eqr=eqr, eqh=eqh)
                               }
    ### Konsolenoutput (Teil 2) ausgeben lassen
                               if( isFALSE(iterativ) && excludeLinkingDif && !is.null(eld[["info2"]])) {
                                   cat("\nItems with DIF:\n")
                                   print(eatTools::roundDF(eld[["info2"]][,1:2], digits = 3)); flush.console()
                               }
                               cat("\n")
                               print(eatTools::roundDF(eld[["info"]])); flush.console()
                               cat("\n")
                               if(!is.null(mess1)) {message(mess1); cat("\n")}
    ### Output fuer die Methoden robust und Haberman in die einheitliche Struktur der anderen Methoden bringen
                               if(method %in% c("robust", "Haberman")) {
                                  eld <- createOutput(method=method, eqr=eqr, prm=prm, eqh=eqh, info=eld[["info"]])
                               }
                               ret <- list ( eq = eld[["eq"]], items = prmDim, info = eld[["info"]], method = method )
    ### hier jetzt einen PCM-spezifischen Output ausgeben lassen!
                               ret <- eqPartialCredit(ret=ret, cat=cat, eld=eld, prmM = prmM, allN=allN, excludeLinkingDif=excludeLinkingDif)
                               attr(ret, "unequalCat") <- attr(prmM, "unequalCat")# nicht schoen: welche Items hier wegen ungleicher Kategorienanzahl in Fokus- und Referenzgruppe ausgeschlossen werden, wird ueber 
                               return(ret)}, simplify =FALSE)                   ### Attribute bestimmt, die nun wieder aus den verschachtelten Schleifen hinaus transportiert werden muessen (siehe untere Zeile bspw.)
                       attr(dimN, "unequalCat") <- unlist(lapply(dimN, FUN = function(x) {attr(x, "unequalCat")}))
                       return(dimN) }, simplify = FALSE)
              attr(items, "unequalCat") <- unlist(lapply(items, FUN = function(x) {attr(x, "unequalCat")}))
              ret  <- list ( items = items, results = results)                  ### die Klasse des Rueckgabeobjekts heisst hier "eq2tom", das ist das Equatingobjekt
              class(ret) <- c("eq2tom", class(ret))                             ### fuer 2 Messzeitpunkte (time of measurement)
              attr(ret, "allN") <- allN
              return(ret)                                                       ### "results"-Objekt wird durchgeschleift
              }  }

### funktion identifiziert items, die in fokus- und referenzgruppe unterschiedliche anzahl von kategorien haben 
checkCatConsistency <- function(foc, ref, rem) {
   foc[,"stamm"] <- eatTools::crop(stringr::str_remove(foc[,"item"], pattern= foc[,"category"]), "_")
   comm <- unique(intersect(foc[,"stamm"], ref[,"itemOri"]))
   ref1 <- by(data = ref, INDICES = ref[,"itemOri"], FUN = function(i) {
           weg <- NULL
           if(i[1,"itemOri"] %in% foc[,"stamm"]) {
              focI <- subset(foc, stamm == i[1,"itemOri"])
              if(nrow(focI) != nrow(i)) {
                 cli::cli_warn(c(paste0("Item '",i[1,"itemOri"],"': Number of item categories differ between focus and reference group"), "i"=paste0("Focus group: categories '", paste(c(0, eatTools::removeNonNumeric(eatTools::halveString(focI[,"item"], "_", first=FALSE)[,2])), collapse="', '"), "'"), "i"=paste0("reference group: categories '",paste(c(0,eatTools::removeNonNumeric(i[,"category"])), collapse= "', '"), "'")))
                 weg <- i[1,"itemOri"]
                 if(rem) {i <- NULL}
              }
           }
           return(list(i=i, weg=weg))})
   ref2 <- do.call("rbind", lapply(ref1, FUN = function(r) {r[["i"]]}))
   attr(ref2, "unequalCat") <- unlist(lapply(ref1, FUN = function(r) {r[["weg"]]}))
   return(ref2)}              
