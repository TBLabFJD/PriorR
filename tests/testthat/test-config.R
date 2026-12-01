test_that("priorr.cfg: key: value lines, comments and Windows paths", {
  f <- tempfile()
  writeLines(c("# comment", "", "shared_folder: Z:\\priorr_datos", "data_folders: Genomes=/data/g; Home=~", "threads: 8"), f)
  cfg <- read_config(f)
  expect_equal(cfg$shared_folder, "Z:\\priorr_datos")
  expect_equal(cfg$threads, "8")
  roots <- parse_roots(cfg$data_folders)
  expect_equal(names(roots), c("Genomes", "Home"))
  expect_equal(unname(roots["Home"]), path.expand("~"))
  expect_equal(read_config(file.path(tempdir(), "missing.cfg")), list())
})

test_that("settings: environment variable > computer config > lab config > default", {
  user_cfg <- tempfile(); lab_home <- tempfile(); dir.create(lab_home)
  withr::local_envvar(PRIORR_USER_CONFIG = user_cfg, PRIORR_WGS_THREADS = "")
  old_home <- priorr_home; priorr_home <<- lab_home; on.exit(priorr_home <<- old_home)
  expect_equal(setting("threads", "PRIORR_WGS_THREADS", "4"), "4")
  writeLines("threads: 6", file.path(lab_home, "priorr.cfg"))
  expect_equal(setting("threads", "PRIORR_WGS_THREADS", "4"), "6")
  writeLines("threads: 2", user_cfg)
  expect_equal(setting("threads", "PRIORR_WGS_THREADS", "4"), "2")
  withr::local_envvar(PRIORR_WGS_THREADS = "12")
  expect_equal(setting("threads", "PRIORR_WGS_THREADS", "4"), "12")
})

test_that("first-run setup only on a user's computer without a configured shared folder", {
  lab_home <- tempfile(); dir.create(lab_home)
  old_home <- priorr_home; priorr_home <<- lab_home; on.exit(priorr_home <<- old_home)
  withr::local_envvar(PRIORR_USER_CONFIG = tempfile(), PRIORR_SHARED_DIR = "", PRIORR_LOCAL = "1")
  expect_false(shared_folder_configured())
  withr::local_envvar(PRIORR_LOCAL = "")
  expect_true(shared_folder_configured())                       # a server: no setup
  withr::local_envvar(PRIORR_LOCAL = "1")
  writeLines("shared_folder: /mnt/lab", file.path(lab_home, "priorr.cfg"))
  expect_true(shared_folder_configured())                       # configured for the whole lab
})

test_that("the setup saves the shared folder in the computer config", {
  lab_home <- tempfile(); dir.create(lab_home)
  old_home <- priorr_home; priorr_home <<- lab_home
  old_shared <- shared_dir
  on.exit({ priorr_home <<- old_home; shared_dir <<- old_shared })
  user_cfg <- tempfile()
  withr::local_envvar(PRIORR_USER_CONFIG = user_cfg, PRIORR_SHARED_DIR = "", PRIORR_LOCAL = "1",
                      PRIORR_LOCAL_SHARED = tempfile("local-shared-"))
  testServer(setup_server, {
    session$setInputs(mode = "local", save = 1)
  })
  expect_equal(read_config(user_cfg)$shared_folder, local_shared_dir())
  expect_equal(shared_dir, local_shared_dir())
  expect_true(shared_folder_configured())
})

test_that("folders of the lab configuration can be relative to the PriorR folder", {
  expect_true(is_absolute_path("/data/x")); expect_true(is_absolute_path("~/x"))
  expect_true(is_absolute_path("D:\\priorr")); expect_true(is_absolute_path("\\\\server\\genetics"))
  expect_false(is_absolute_path("shared")); expect_false(is_absolute_path("data/shared"))
  old <- priorr_home
  priorr_home <<- tempfile("priorr-home-"); dir.create(priorr_home)
  writeLines("shared_folder: shared", file.path(priorr_home, "priorr.cfg"))
  withr::with_envvar(c(PRIORR_SHARED_DIR = "", PRIORR_USER_CONFIG = tempfile()), {
    expect_equal(setting("shared_folder", "PRIORR_SHARED_DIR", "x"), file.path(priorr_home, "shared"))
  })
  priorr_home <<- old
})

test_that("the command line administration creates an administrator and changes passwords", {
  shared <- tempfile("admin-shared-"); dir.create(shared)
  run <- function(..., password) withr::with_dir(app_dir, withr::with_envvar(
    c(PRIORR_SHARED_DIR = shared, PRIORR_ADMIN_PASSWORD = password, R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep)),
    suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), c("Program_files/scripts/priorr_admin.R", ...), stdout = TRUE, stderr = TRUE))))
  expect_match(paste(run("create-admin", "maria", password = "primera123"), collapse = " "), "Administrator maria created")
  expect_match(paste(run("reset-password", "MARIA", password = "segunda123"), collapse = " "), "Password of MARIA changed")
  expect_match(paste(run("reset-password", "nadie", password = "x"), collapse = " "), "No user nadie")
  old <- shared_dir; shared_dir <<- shared
  expect_null(authenticate("maria", "primera123"))
  expect_true(authenticate("maria", "segunda123")$is_admin)
  shared_dir <<- old
})

test_that("the Windows user folders are offered (also in OneDrive) and a pasted path is cleaned", {
  home <- tempfile("user"); od <- file.path(home, "OneDrive - Hospital")
  dir.create(file.path(home, "Downloads"), recursive = TRUE); dir.create(file.path(home, "Documents"))
  dir.create(file.path(od, "Desktop"), recursive = TRUE)
  f <- windows_user_folders(home, od)
  expect_equal(names(f), c("Home", "Desktop", "Downloads", "Documents"))
  slash <- function(x) gsub("\\\\", "/", x)   # Windows: tempfile() gives backslashes
  expect_equal(unname(f[["Desktop"]]), slash(file.path(od, "Desktop")))
  expect_equal(unname(f[["Downloads"]]), slash(file.path(home, "Downloads")))
  expect_equal(names(windows_user_folders(home, "")), c("Home", "Downloads", "Documents"))
  expect_equal(clean_pasted_path(' "C:\\Users\\ana\\Downloads\\S01.tsv.gz" '), "C:\\Users\\ana\\Downloads\\S01.tsv.gz")
  expect_equal(clean_pasted_path("'\\\\server\\genetics\\S01.tsv.gz'"), "\\\\server\\genetics\\S01.tsv.gz")
  expect_null(clean_pasted_path("  "))
  expect_null(clean_pasted_path(NULL))
})

test_that("a pasted path opens the file", {
  f <- tempfile(fileext = ".tsv"); writeLines("a", f)
  shiny::testServer(function(input, output, session) {
    p <- open_file_server("file", input, output)
    session$userData$p <- p
  }, {
    session$setInputs(file_paste = sprintf('"%s"', f))
    session$elapse(1000)
    expect_equal(session$userData$p(), normalizePath(f, winslash = "/"))
    session$setInputs(file_paste = "/no/such/file.tsv")
    session$elapse(1000)
    expect_equal(session$userData$p(), normalizePath(f, winslash = "/"))
  })
})

test_that("an uploaded panel can be removed", {
  f <- tempfile(fileext = ".txt"); writeLines(c("ABCA4", "USH2A"), f)
  shiny::testServer(function(input, output, session) session$userData$p <- removable_file(input, "panel_file"), {
    session$setInputs(panel_file = data.frame(name = "panel.txt", datapath = f, stringsAsFactors = FALSE))
    expect_equal(session$userData$p(), f)
    session$setInputs(panel_file_remove = 1)
    expect_null(session$userData$p())
  })
})
