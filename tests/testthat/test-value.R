# Tests for value.R - core value class and utilities

test_that("zero_grad resets gradient to zero", {
  x <- val(3)
  y <- x^2
  backward(y)
  expect_equal(grad(x), 6)

  zero_grad(y)
  expect_equal(grad(x), 0)
  expect_equal(grad(y), 0)
})

test_that("zero_grad works on intermediate nodes", {
  x <- val(2)
  y <- val(3)
  z <- x * y
  w <- z + x
  backward(w)

  expect_equal(grad(x), 4)  # dw/dx = y + 1 = 4
  expect_equal(grad(y), 2)  # dw/dy = x = 2

  zero_grad(w)
  expect_equal(grad(x), 0)
  expect_equal(grad(y), 0)
  expect_equal(grad(z), 0)
})

test_that("zero_grad works on vectors", {
  x <- val(c(1, 2, 3))
  y <- sum(x^2)
  backward(y)
  expect_equal(as.vector(grad(x, drop = FALSE)), c(2, 4, 6))

  zero_grad(y)
  expect_equal(as.vector(grad(x, drop = FALSE)), c(0, 0, 0))
})

test_that("zero_grad.list resets all parameters", {
  x <- val(2)
  y <- val(3)
  params <- list(x, y)

  z <- x^2 + y^2
  backward(z)
  expect_equal(grad(x), 4)
  expect_equal(grad(y), 6)

  zero_grad(params)
  expect_equal(grad(x), 0)
  expect_equal(grad(y), 0)
})

test_that("zero_grad returns invisibly", {
  x <- val(3)
  y <- x^2
  backward(y)

  result <- zero_grad(y)
  expect_identical(result, y)
})

test_that("zero_grad.list returns invisibly", {
  params <- list(val(1), val(2))
  result <- zero_grad(params)
  expect_identical(result, params)
})

test_that("zero_grad.default does nothing for non-values", {
  x <- 5
  result <- zero_grad(x)
  expect_equal(result, 5)
})

test_that("zero_grad allows gradient recomputation", {
  x <- val(3)

  # First computation
  y1 <- x^2
  backward(y1)
  expect_equal(grad(x), 6)

  # Reset and recompute with different output
  zero_grad(y1)
  y2 <- x^3
  backward(y2)
  expect_equal(grad(x), 27)  # 3*x^2 = 27
})

test_that("zero_grad handles deep computational graphs", {
  x <- val(2)
  y <- x
  for (i in 1:5) {
    y <- y * x
  }
  # y = x^6
  backward(y)
  expect_equal(grad(x), 6 * 2^5)  # 192

  zero_grad(y)
  expect_equal(grad(x), 0)
})


# --- print.value tests ---

test_that("print.value displays scalar values", {
  x <- val(5)
  output <- capture.output(print(x))
  expect_true(any(grepl("value", output)))
  expect_true(any(grepl("5", output)))
})

test_that("print.value displays labeled values", {
  x <- val(3, label = "my_var")
  output <- capture.output(print(x))
  expect_true(any(grepl("my_var", output)))
})

test_that("print.value displays matrix values", {
  m <- val(matrix(1:4, 2, 2))
  output <- capture.output(print(m))
  expect_true(any(grepl("2x2", output)))
})

test_that("print.value respects depth parameter", {
  x <- val(2)
  y <- x^2
  z <- y + x

  # depth=0 should show only top node

  output_d0 <- capture.output(print(z, depth = 0))
  output_inf <- capture.output(print(z, depth = Inf))
  expect_true(length(output_inf) >= length(output_d0))
})

test_that("print.value works with custom indent", {
  x <- val(2)
  y <- x^2
  output <- capture.output(print(y, indent = "    "))
  expect_true(length(output) >= 1)
})


# --- data methods tests ---

test_that("data.default converts numeric to matrix", {
  result <- get_data(5)
  expect_true(is.matrix(result))
  expect_equal(result[1, 1], 5)
})

test_that("data.default converts vector to column matrix", {
  result <- get_data(c(1, 2, 3))
  expect_true(is.matrix(result))
  expect_equal(nrow(result), 3)
  expect_equal(ncol(result), 1)
})

test_that("data<- assignment updates value in place", {
  x <- val(5)
  expect_equal(get_data(x), 5)

  get_data(x) <- 10
  expect_equal(get_data(x), 10)
})

test_that("data<- assignment works with vectors", {
  x <- val(c(1, 2, 3))
  get_data(x) <- c(4, 5, 6)
  expect_equal(get_data(x, drop = FALSE)[, 1], c(4, 5, 6))
})

test_that("data<-.default works on numeric", {
  x <- 5
  get_data(x) <- 10
  expect_true(is.matrix(x))
  expect_equal(x[1, 1], 10)
})


# --- grad.default tests ---

test_that("grad.default returns zero matrix for numeric", {
  result <- grad(5)
  expect_true(is.matrix(result))
  expect_equal(result[1, 1], 0)
})

test_that("grad.default returns zero matrix for vectors", {
  result <- grad(c(1, 2, 3))
  expect_true(is.matrix(result))
  expect_equal(nrow(result), 3)
  expect_true(all(result == 0))
})


# --- backward.default tests ---

test_that("backward.default does nothing for non-values", {
  # Should not error
  expect_silent(backward(5))
})


# --- as_matrix error handling ---

test_that("as_matrix errors on non-numeric", {
  expect_error(val("hello"), "expected numeric")
})
