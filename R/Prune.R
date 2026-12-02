
#====================================================================
# Prune elements based on pairwise similarity R^2
#====================================================================
Prune <- function(X, alpha = 0.95, pos = NULL, d.max = NULL,
                  centered = FALSE, scaled = FALSE,
                  verbose = FALSE)
{
    if(length(dim(X)) != 2L) {
      stop("'X' must be a matrix")
    }

    if(!(all(0 < alpha) & all(alpha < 1))){
      stop("Parameter 'alpha' must be numeric between 0 < alpha < 1")
    }

    if(is.null(pos)){
      if(!is.null(d.max)){
        message(" Maximum distance 'd.max' is ignored when vector 'pos=NULL'")
        d.max <- NULL
      }

    }else{
      pos <- as.vector(pos)
      stopifnot(ncol(X) == length(pos))
      if(any(is.na(pos))){
        stop("'pos' must be a numeric/integer vector with no NA's")
      }

      if(is.null(d.max)){
        stop("A maximum distance 'd.max' must be provided along with the vector 'pos'")
      }else{
        dr <- diff(range(pos))
        if(d.max > dr){
          stop("'d.max' value must be at most max(pos)-min(pos) = ",dr)
        }
      }
    }

    if(all(c("scaled:center","scaled:scale") %in% names(attributes(X)))){
      if(!(centered & scaled)){
        stop("Columns of 'X' are centered and scaled as per the 'base::scale' function.\n",
             "  Set inputs 'centered=TRUE' and 'scaled=TRUE' if a centering to mean zero and\n",
             "  scaling to standard deviation one was applied to 'X'")
      }
    }

    #dyn.load("c_prune.so")
    return(.Call("R_prune", X, alpha, pos, d.max,
                 centered, scaled, verbose))
    #dyn.unload("c_prune.so")
}
