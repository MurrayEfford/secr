## AICcompatible(): c-hat and likelihood-component elements
library(secr)

test_that("AICcompatible returns chat and likelihood elements", {
    a <- AICcompatible(secrdemo.0, secrdemo.b)
    expect_true(all(c("chat", "likelihood") %in% names(a)))
    expect_true(a["chat"] && a["likelihood"])
})

test_that("differing c-hat makes models incompatible for AIC", {
    ob2 <- secrdemo.0
    ob2$details$chat <- c(1.5, 1)
    expect_false(AICcompatible(secrdemo.0, ob2)["chat"])
    expect_warning(AIC(secrdemo.0, ob2), "not compatible")
    ## same c-hat to within rounding, or NULL against 1, is acceptable
    ob3 <- secrdemo.0
    ob3$details$chat <- c(1, 1)
    ob4 <- secrdemo.0
    ob4$details$chat <- NULL
    expect_true(AICcompatible(ob3, ob4)["chat"])
    ob5 <- secrdemo.0
    ob5$details$chat <- c(1.5, 1) * (1 + 1e-9)
    expect_true(AICcompatible(ob2, ob5)["chat"])
})

test_that("commonChat returns models with one c-hat that pass AICcompatible", {
    cs <- suppressWarnings(commonChat(secrlist(a = secrdemo.0, b = secrdemo.b), chat = c(1, 1, 1)))
    expect_s3_class(cs, "secrlist")
    expect_equal(names(cs), c("a", "b"))
    expect_true(all(AICcompatible(cs)))
    expect_equal(as.numeric(attr(cs, "chat")), c(1, 1, 1))
    expect_equal(as.numeric(logLik(cs$a)), as.numeric(logLik(secrdemo.0)), tolerance = 1e-4)
    expect_error(commonChat(secrdemo.0), "at least two")
})
