function(set_git_version)
	# Obtain the git hash and store it to a variable
	execute_process(
		COMMAND git log -1 --pretty=format:%H 
		COMMAND cut -c1-7
		OUTPUT_VARIABLE GITHASH
		OUTPUT_STRIP_TRAILING_WHITESPACE
	)
    message("-- By <" $ENV{USER} "> at git commit <" ${GITHASH} ">")

 	execute_process(COMMAND git rev-parse HEAD
        OUTPUT_VARIABLE GIT_COMMIT
        OUTPUT_STRIP_TRAILING_WHITESPACE)

    execute_process(COMMAND git log -1 --date=iso --pretty=format:%cd
        OUTPUT_VARIABLE GIT_DATE
        OUTPUT_STRIP_TRAILING_WHITESPACE)

    string(TIMESTAMP COMPILE_DATE "%Y-%m-%d %H:%M:%S")


    execute_process(COMMAND git rev-parse --abbrev-ref HEAD
        OUTPUT_VARIABLE GIT_BRANCH
        OUTPUT_STRIP_TRAILING_WHITESPACE)

#    set(GITHASH "${GITHASH}" PARENT_SCOPE)
	# Add the githash definition
#	add_definitions(-DGITHASH="${GITHASH}")
	# Add username definition
#	add_definitions(-DUSER="$ENV{USER}")

    # Set output path to build directory
   	set(GIT_VERSION_FILE "${CMAKE_BINARY_DIR}/generated/mod_git.f90")
	file(MAKE_DIRECTORY "${CMAKE_BINARY_DIR}/generated")

    # Write the file
    file(WRITE ${GIT_VERSION_FILE} "module mod_git\n")
     file(APPEND ${GIT_VERSION_FILE} "  implicit none\n")
    file(APPEND ${GIT_VERSION_FILE} "  character(len=*), parameter :: git_commit  = \"${GIT_COMMIT}\"\n")
    file(APPEND ${GIT_VERSION_FILE} "  character(len=*), parameter :: git_branch  = \"${GIT_BRANCH}\"\n")
    file(APPEND ${GIT_VERSION_FILE} "  character(len=*), parameter :: git_date = \"${GIT_DATE}\"\n")
    file(APPEND ${GIT_VERSION_FILE} "  character(len=*), parameter :: compile_date = \"${COMPILE_DATE}\"\n")
    file(APPEND ${GIT_VERSION_FILE} "end module mod_git\n")


    # Export path
    set(GIT_VERSION_FILE ${GIT_VERSION_FILE} PARENT_SCOPE)
endfunction()
