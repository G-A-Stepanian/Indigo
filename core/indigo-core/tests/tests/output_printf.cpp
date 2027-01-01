/****************************************************************************
 * Copyright (C) from 2009 to Present EPAM Systems.
 *
 * This file is part of Indigo toolkit.
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 * http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 ***************************************************************************/

#include <gtest/gtest.h>

#include <cwchar>

#include <base_cpp/array.h>
#include <base_cpp/exception.h>
#include <base_cpp/output.h>

#ifndef _WIN32
#include <sys/wait.h>
#include <unistd.h>
#endif

using namespace indigo;

TEST(IndigoCoreOutputTest, printfFormatsText)
{
    Array<char> buf;
    ArrayOutput out(buf);
    out.printf("%s-%d", "abc", 42);
    out.writeChar(0);
    EXPECT_STREQ("abc-42", buf.ptr());
}

#ifndef _WIN32
// A wide character that the "C" locale cannot encode makes vsnprintf fail (EILSEQ).
// The call runs in a child process with a time limit, so a call that never returns
// fails the test instead of blocking the test run.
TEST(IndigoCoreOutputTest, printfThrowsOnLibcError)
{
    pid_t pid = fork();
    ASSERT_NE(-1, pid);
    if (pid == 0)
    {
        alarm(10);
        int code = 2;
        try
        {
            Array<char> buf;
            ArrayOutput out(buf);
            const wchar_t text[] = {0x100, 0};
            out.printf("%ls", text);
            code = 1;
        }
        catch (Output::Error&)
        {
            code = 0;
        }
        catch (...)
        {
            code = 3;
        }
        _exit(code);
    }

    int status = 0;
    ASSERT_EQ(pid, waitpid(pid, &status, 0));
    ASSERT_TRUE(WIFEXITED(status)) << "the call did not return (signal " << (WIFSIGNALED(status) ? WTERMSIG(status) : 0) << ")";
    EXPECT_EQ(0, WEXITSTATUS(status)) << "1: no error, 2: not finished, 3: another exception";
}
#endif
