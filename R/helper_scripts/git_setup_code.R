## Git setup

install.packages(c("usethis", "gitcreds"))
usethis::use_git_config(user.name = "courtlandkelly", user.email = "courtlandkelly@gmail.com")
usethis::create_github_token()   # opens GitHub to make a PAT (select repo, workflow scopes)
gitcreds::gitcreds_set()         # paste the token when prompted

#if you want to skip any files, open the .gitigron file and list those folder/filepaths there

usethis::use_github()
